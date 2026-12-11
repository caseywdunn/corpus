"""Per-paper pipeline orchestrator.

:func:`run_pdf_processing_pipeline` is the work loop for one PDF —
copies it into a temp dir, runs the huge-document gate, then walks
through scan_detection, pdf_preparation, docling_extraction,
metadata_extraction, text_chunking, the Pass 2.5/3a/3b/3c figure
passes, figure_crossref, taxa_and_lexicon_extraction, figures_report,
and quality_gates. Each stage is wrapped in :func:`_stage` so timing
and structured failures land on processing_summary.

Per-stage resume (#28) skips stages whose artifact is already on
disk; the caller passes ``resume=True`` and per-stage guards do the
checks. summary.json is the nuclear option (delete to force full
reprocessing); deleting any single artifact selectively re-runs only
that stage.
"""
from __future__ import annotations

import json
import logging
import shutil
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, List, Optional

from bib import BibIndex, keeppages_for_pdf, ocrlang_for_pdf, ocrmode_for_pdf

from . import stamp_artifact
from .annotate import _extract_taxa_and_lexicons
from .chunking import chunk_text
from .config import CONFIG
from .build_inputs import config_fingerprints as _config_fingerprints, surname_recovery_inputs
from .extract import extract_docling_content
from .figure_materialization import rebuild_figure_base
from .figure_passes import (
    _crossref_chunks_and_figures,
    _pass25_annotate_figures,
    _pass3b_annotate_rois,
)
from .figures import generate_figures_report, resolve_compound_figures
from .grobid_client import GrobidClient
from .metadata import extract_metadata
from .pageselect import annotate_source_pages, selection_for, write_subset
from .scan import prepare_pdf
from .stage_worker import annotate_figure_rois as _pass3a_annotate_rois, detect_scan_type
from .taxa import TaxonomyDB
from .stages import (
    _HugeDocumentError,
    _expected_fingerprints_for_run,
    _metadata_fingerprint_for_pdf,
    _pdf_page_count,
    _run_quality_gates,
    _should_run_stage,
    _stage,
    _utcnow_iso,
)

logger = logging.getLogger(__name__)


class _PaperLogAdapter(logging.LoggerAdapter):
    """Prepend ``[<pdf_stem>]`` to every record so per-stage progress
    lines stay attributable inside the per-paper log AND in the noisy
    multi-paper console stream (where docling/transformers/httpx output
    drowns out the unprefixed "Chunking text..." line)."""

    def process(self, msg, kwargs):
        return f"[{self.extra['pdf']}] {msg}", kwargs


@contextmanager
def _docling_log_context(pdf_name: str, short_hash: str):
    """Annotate docling's per-document banner lines with the paper they
    refer to.

    Every PDF is staged under ``<hash_dir>/processed.pdf`` before being
    handed to docling, so docling logs identical
    ``Processing document processed.pdf`` /
    ``Finished converting document processed.pdf in N sec``
    lines for every paper in a batch. When ten of those interleave with
    docling's model-loading chatter, operators can't tell which paper
    each pertains to.

    Install a record-mutating filter on every root handler for the
    duration of the docling call; remove it on exit. We only mutate
    records whose formatted message contains the literal banner —
    docling's generic chatter (model downloads, factory initialization)
    is untouched.
    """
    annotation = f"  [{pdf_name}.pdf ({short_hash})]"

    class _Filter(logging.Filter):
        def filter(self, record: logging.LogRecord) -> bool:
            try:
                msg = record.getMessage()
            except Exception:
                return True
            if (
                "Processing document processed.pdf" in msg
                or "Finished converting document processed.pdf" in msg
            ):
                # Lock in the already-substituted message and append the
                # annotation; clearing args prevents the handler from
                # re-applying %-formatting on the now-literal string.
                record.msg = msg + annotation
                record.args = ()
            return True

    filt = _Filter()
    # Attach to root-level handlers: docling's submodule records
    # propagate up through the root logger, and handlers there run
    # their .filter() on every record they receive (including
    # propagated ones). Logger-level filters wouldn't suffice — those
    # only fire for records originated at that logger.
    handlers = list(logging.getLogger().handlers)
    for h in handlers:
        h.addFilter(filt)
    try:
        yield
    finally:
        for h in handlers:
            h.removeFilter(filt)


def _pages_note(processing_summary: Dict[str, Any]) -> str:
    """`" (314 pages)"` for a heartbeat line, or empty when unknown.

    The two stages that go silent for minutes are OCR and docling layout,
    and page count is the whole explanation — 3m20s on a 27-page scan,
    far longer on the 314-page Totton monograph (#170). Recorded by the
    huge_document_check stage, which runs first.
    """
    n = processing_summary.get("page_count")
    return f" ({n} pages)" if n else ""


def run_pdf_processing_pipeline(
    pdf_path: Path,
    hash_dir: Path,
    temp_dir: Path,
    grobid_client: Optional[GrobidClient] = None,
    taxonomy_db: Optional[TaxonomyDB] = None,
    lexicons: Optional[Dict[str, Dict[str, Dict]]] = None,
    content_aware_figures: bool = False,
    vision_backend=None,
    bib_index: Optional[BibIndex] = None,
    resume: bool = False,
    taxonomy_fingerprint: Optional[Dict[str, Any]] = None,
    lexicon_fingerprints: Optional[Dict[str, Dict[str, Any]]] = None,
    run_config_fingerprints: Optional[Dict[str, Dict[str, Any]]] = None,
    grobid_context: Optional[Dict[str, Any]] = None,
    surname_catalog: Optional[Dict] = None,
    surname_producer: Optional[Dict] = None,
) -> Dict:
    """Run the per-PDF processing pipeline and return a summary dict.

    Called inside a :func:`per_pdf_file_log` block by the main loop, so all
    ``logging`` calls here are captured to ``<hash_dir>/pipeline.log``.
    """
    pdf_name = pdf_path.stem
    plog = _PaperLogAdapter(logger, {"pdf": pdf_name})
    temp_pdf = temp_dir / f"{pdf_name}.pdf"

    # Copy PDF to temp directory for processing
    shutil.copy2(pdf_path, temp_pdf)

    # Create subdirectories in hash directory
    figures_dir = hash_dir / "figures"
    figures_dir.mkdir(exist_ok=True)
    if grobid_context is None:
        grobid_context = {"enabled": grobid_client is not None,
                          "available": grobid_client is not None, "service_version": None}
    if surname_catalog is None:
        surname_catalog, surname_producer = surname_recovery_inputs(bib_index)
    elif surname_producer is None:
        from .surname_recovery import surname_recovery_producer
        surname_producer = surname_recovery_producer(surname_catalog)
    from functools import partial
    extract_with_sources = partial(extract_docling_content, surname_catalog=surname_catalog,
                                   surname_producer=surname_producer)
    if run_config_fingerprints is None:
        run_config_fingerprints = _config_fingerprints(
            {**CONFIG, "grobid": {**CONFIG.get("grobid", {}), "disable": not grobid_context["enabled"]}},
            panel_mode=getattr(vision_backend, "panel_mode", "vision-" + vision_backend.name) if vision_backend is not None
            else ("ocr" if content_aware_figures else "off"),
            vision_model=getattr(vision_backend, "_model_id", getattr(vision_backend, "model", None)),
            resolved_vision_producer=getattr(vision_backend, "producer", None),
            surname_producer=surname_producer)

    processing_summary = {
        "original_pdf": str(pdf_path),
        "started_at": _utcnow_iso(),
        "processing_steps": [],   # legacy: stage names, success only
        "files_created": [],
        "errors": [],             # legacy free-text; kept for backwards compat
        "stage_timings": [],      # #34: per-stage timing, success or fail
        "stage_failures": [],     # #34: structured failure records
        "skipped_stages": [],     # #28: stages whose artifact was already present
    }

    try:
        # Page selection (#188) — before anything looks at the document,
        # because the whole point is that front matter distorts what
        # detection concludes about the body behind it. Rebinding `temp_pdf`
        # is the entire mechanism: `detect_scan_type` and `prepare_pdf` both
        # read that name, so no change to scan.py is needed.
        #
        # Not gated with `_should_run_stage`. Gating would mean adding it to
        # `_CORE_STAGES`, which invalidates the outer gate of every corpus
        # already built. The subset is cheap and deterministic, and the
        # `keeppages` fingerprint on the OCR-dependent stages is what
        # actually drives re-runs.
        keeppages = keeppages_for_pdf(bib_index, pdf_path.name)
        page_selection: List[int] = []
        selection_warnings: List[str] = []
        if keeppages:
            with _stage(processing_summary, "page_selection", logger_=plog, hash_dir=hash_dir):
                page_selection, selection_warnings = selection_for(
                    keeppages, temp_pdf, name=pdf_name)
                subset_pdf = temp_dir / f"{pdf_name}.subset.pdf"
                if write_subset(temp_pdf, subset_pdf, page_selection):
                    temp_pdf = subset_pdf
                    plog.info("keeppages=%s: keeping %d of the file's pages",
                              keeppages, len(page_selection))
                else:
                    # Empty selection, or one that covers the whole file.
                    page_selection = []

        # Huge-document gate (#35) — skip-and-flag PDFs above max_pages
        # before any expensive stage runs. Runs *after* the selection so a
        # 6,000-page bound volume can be brought into scope by selecting the
        # paper out of it — which is what the gate's own error text asks for.
        with _stage(processing_summary, "huge_document_check", logger_=plog, hash_dir=hash_dir,
                    input_fingerprint={"config": run_config_fingerprints["huge_document_check"]}):
            max_pages = int(CONFIG.get("huge_document", {}).get("max_pages", 5000))
            n_pages = _pdf_page_count(temp_pdf)
            if n_pages is not None:
                processing_summary["page_count"] = n_pages
                if n_pages > max_pages:
                    raise _HugeDocumentError(
                        f"PDF has {n_pages} pages (max: {max_pages}); skipping. "
                        "Pre-split this paper or raise huge_document.max_pages "
                        "to process it."
                    )
            processing_summary["processing_steps"].append("huge_document_check")

        # ── scan_detection ──────────────────────────────────────────
        # #176 — the bib may pin this document's OCR language packs. It is
        # read here, straight off the BibIndex, rather than from
        # metadata.json: metadata_extraction runs four stages later, and
        # the pin has to be in hand before the first OCR decision.
        #
        # The same value fingerprints scan_detection and pdf_preparation,
        # so adding, changing or removing the tag re-runs both on
        # --resume. Without that the feature would be a trap: the operator
        # edits the bib, re-runs, and the stage is skipped because its
        # artifact is already on disk.
        ocrlang = ocrlang_for_pdf(bib_index, pdf_path.name)
        ocrmode = ocrmode_for_pdf(bib_index, pdf_path.name)
        ocr_fingerprints = _expected_fingerprints_for_run(
            config_fingerprints=run_config_fingerprints,
            metadata_fingerprint=_metadata_fingerprint_for_pdf(
                bib_index, pdf_path.name, grobid_context=grobid_context, hash_dir=hash_dir),
            ocrlang=ocrlang, ocrmode=ocrmode, keeppages=keeppages)
        scan_fingerprint = ocr_fingerprints.get("scan_detection", {})
        prep_fingerprint = ocr_fingerprints.get("pdf_preparation", {})

        detection_file = hash_dir / "scan_detection.json"
        if _should_run_stage("scan_detection", hash_dir=hash_dir,
                             resume=resume, processing_summary=processing_summary,
                             expected_fingerprint=scan_fingerprint):
            with _stage(processing_summary, "scan_detection", logger_=plog, hash_dir=hash_dir,
                        input_fingerprint=scan_fingerprint):
                plog.info("Detecting scan type...")
                if ocrlang:
                    plog.info("OCR language pinned by bib: %s", ocrlang)
                if ocrmode:
                    plog.info("OCR mode pinned by bib: %s", ocrmode)
                detection_result = detect_scan_type(
                    temp_pdf, ocrlang=ocrlang, ocrmode=ocrmode,
                )
                if page_selection:
                    # The resolved list *is* the subset->source map: subset
                    # page i is keeppages_selected[i - 1]. Recording it here
                    # rather than an offset structure means there is nothing
                    # to keep in sync, and it makes a clamp visible instead
                    # of something a reader has to infer from a page count.
                    detection_result["keeppages"] = keeppages
                    detection_result["keeppages_selected"] = page_selection
                    if selection_warnings:
                        detection_result["keeppages_warnings"] = selection_warnings
                with open(detection_file, "w") as f:
                    json.dump(stamp_artifact(detection_result), f, indent=2)
                processing_summary["files_created"].append(str(detection_file))
                processing_summary["processing_steps"].append("scan_detection")
        else:
            with open(detection_file) as f:
                detection_result = json.load(f)

        # ── pdf_preparation ─────────────────────────────────────────
        processed_pdf = hash_dir / "processed.pdf"
        if _should_run_stage("pdf_preparation", hash_dir=hash_dir,
                             resume=resume, processing_summary=processing_summary,
                             expected_fingerprint=prep_fingerprint):
            with _stage(processing_summary, "pdf_preparation", logger_=plog,
                        heartbeat_detail=_pages_note(processing_summary), hash_dir=hash_dir,
                        input_fingerprint=prep_fingerprint):
                plog.info("Preparing PDF...")
                ocr_outcome = prepare_pdf(temp_pdf, detection_result, processed_pdf)
                # A new preparation can find no repair candidates. Retire its
                # prior receipt instead of reusing evidence from an old policy.
                retired_native_receipt = detection_result.pop("native_text_recovery", None)
                prior_attempts = detection_result.pop("ocr_attempts", None)
                # #254 — pages the per-page OCR timeout gave up on. ocrmypdf
                # copies the un-OCR'd image through and exits 0, so without
                # this the loss reaches summary.json as nothing at all: the
                # document records status=success with no stage_failures, and
                # the only trace is a warning in one array task's log.
                # scan_detection.json is where OCR's account of the document
                # already lives, and it is what _run_quality_gates reads.
                if ocr_outcome or retired_native_receipt is not None or prior_attempts is not None:
                    detection_result.update(ocr_outcome or {})
                    with open(detection_file, "w") as f:
                        json.dump(stamp_artifact(detection_result), f, indent=2)
                processing_summary["files_created"].append(str(processed_pdf))
                processing_summary["processing_steps"].append("pdf_preparation")

        # ── docling_extraction ─────────────────────────────────────
        text_file = hash_dir / "text.json"
        figures_file = hash_dir / "figures.json"
        docling_doc_file = hash_dir / "docling_doc.json"
        if _should_run_stage("docling_extraction", hash_dir=hash_dir,
                             resume=resume, processing_summary=processing_summary,
                             expected_fingerprint=ocr_fingerprints.get("docling_extraction", {})):
            with _stage(processing_summary, "docling_extraction", logger_=plog,
                        heartbeat_detail=_pages_note(processing_summary), hash_dir=hash_dir,
                        input_fingerprint=ocr_fingerprints.get("docling_extraction", {})):
                plog.info("Extracting text and figures...")
                with _docling_log_context(pdf_name, hash_dir.name):
                    rebuild_figure_base(hash_dir, extract_with_sources,
                                        figures_only=False)
                processing_summary["files_created"].extend([str(text_file), str(figures_file)])
                if docling_doc_file.exists():
                    processing_summary["files_created"].append(str(docling_doc_file))
                processing_summary["processing_steps"].append("docling_extraction")

        # ── metadata_extraction ─────────────────────────────────────
        metadata_file = hash_dir / "metadata.json"
        references_file = hash_dir / "references.json"
        tei_file = hash_dir / "grobid.tei.xml"
        if _should_run_stage("metadata_extraction", hash_dir=hash_dir,
                             resume=resume, processing_summary=processing_summary,
                             expected_fingerprint=ocr_fingerprints.get("metadata_extraction", {})):
            metadata_fp = dict(ocr_fingerprints["metadata_extraction"])
            with _stage(processing_summary, "metadata_extraction", logger_=plog, hash_dir=hash_dir,
                        input_fingerprint=metadata_fp):
                plog.info("Extracting metadata (Grobid)...")
                bib_entry = bib_index.lookup(pdf_path.name) if bib_index is not None else None
                grobid_result = extract_metadata(
                    processed_pdf,
                    metadata_file,
                    references_output=references_file,
                    tei_output=tei_file,
                    grobid_client=grobid_client,
                    original_filename=pdf_path.name,
                    bib_entry=bib_entry,
                    grobid_input=metadata_fp["grobid"],
                )
                # Success of the local metadata writer isn't success of the
                # external extraction. Persist actual evidence so a live
                # service retries per-paper failures through both resume gates.
                metadata_fp["grobid"] = grobid_result["fingerprint"]
                processing_summary["grobid"] = grobid_result
                processing_summary["files_created"].extend(
                    [str(metadata_file), str(references_file)]
                )
                if tei_file.exists():
                    processing_summary["files_created"].append(str(tei_file))
                processing_summary["processing_steps"].append("metadata_extraction")

        # ── text_chunking ──────────────────────────────────────────
        chunks_file = hash_dir / "chunks.json"
        if _should_run_stage("text_chunking", hash_dir=hash_dir,
                             resume=resume, processing_summary=processing_summary,
                             expected_fingerprint=ocr_fingerprints.get("text_chunking", {})):
            with _stage(processing_summary, "text_chunking", logger_=plog, hash_dir=hash_dir,
                        input_fingerprint=ocr_fingerprints.get("text_chunking", {})):
                plog.info("Chunking text...")
                chunk_text(text_file, chunks_output=chunks_file)
                processing_summary["files_created"].append(str(chunks_file))
                processing_summary["processing_steps"].append("text_chunking")

        figure_fp = ocr_fingerprints["figure_materialization"]
        refresh_figures = _should_run_stage(
            "figure_materialization", hash_dir=hash_dir, resume=resume,
            processing_summary=processing_summary, expected_fingerprint=figure_fp)
        if refresh_figures:
            with _stage(processing_summary, "figure_materialization", logger_=plog, hash_dir=hash_dir,
                        input_fingerprint=figure_fp):
                if "docling_extraction" in processing_summary["skipped_stages"]:
                    rebuild_figure_base(hash_dir, extract_with_sources)
                with _stage(processing_summary, "figure_pass25_annotation", logger_=plog, hash_dir=hash_dir):
                    _pass25_annotate_figures(text_file, figures_file)
                if vision_backend is not None:
                    with _stage(processing_summary, "figure_pass3b_rois", logger_=plog, hash_dir=hash_dir):
                        _pass3b_annotate_rois(figures_file, vision_backend)
                elif content_aware_figures:
                    with _stage(processing_summary, "figure_pass3a_rois", logger_=plog, hash_dir=hash_dir):
                        _pass3a_annotate_rois(figures_file)
                if vision_backend is not None or content_aware_figures:
                    with _stage(processing_summary, "figure_pass3c_resolve", logger_=plog, hash_dir=hash_dir):
                        resolve_compound_figures(figures_file)
                processing_summary["processing_steps"].append("figure_materialization")

        crossref_fp = ocr_fingerprints["figure_crossref"]
        if _should_run_stage("figure_crossref", hash_dir=hash_dir,
                             resume=resume and not refresh_figures,
                             processing_summary=processing_summary, expected_fingerprint=crossref_fp):
            with _stage(processing_summary, "figure_crossref", logger_=plog, hash_dir=hash_dir,
                        input_fingerprint=crossref_fp):
                plog.info("Linking chunks to figures...")
                _crossref_chunks_and_figures(figures_file, chunks_file)
                processing_summary["processing_steps"].append("figure_crossref")

        # ── taxa_and_lexicon_extraction ─────────────────────────────────
        # Empty configuration is a materialized decision too: it retires
        # previous outputs. The input_fingerprint captures the
        # taxonomy + per-category content hashes, so editing one
        # lexicon section forces this stage to re-run on --resume.
        # Build via the shared helper (#56) so the outer per-doc
        # gate in main.py and this inner per-stage gate stay in
        # lockstep — same dict shape, same staleness semantics.
        # ocrlang rides along here too: chunks descend from the OCR,
        # so a language change invalidates the taxa pulled out of them.
        taxa_anat_fingerprint = _expected_fingerprints_for_run(
            config_fingerprints=run_config_fingerprints,
            metadata_fingerprint=_metadata_fingerprint_for_pdf(
                bib_index, pdf_path.name, grobid_context=grobid_context, hash_dir=hash_dir),
            ocrlang=ocrlang,
            ocrmode=ocrmode,
            keeppages=keeppages,
            taxonomy_fingerprint=taxonomy_fingerprint if taxonomy_db is not None else None,
            lexicon_fingerprints=lexicon_fingerprints,
        ).get("taxa_and_lexicon_extraction", {})
        if _should_run_stage(
            "taxa_and_lexicon_extraction",
            hash_dir=hash_dir,
            resume=resume,
            processing_summary=processing_summary,
            expected_fingerprint=taxa_anat_fingerprint,
        ):
            with _stage(processing_summary, "taxa_and_lexicon_extraction", logger_=plog,
                        hash_dir=hash_dir, input_fingerprint=taxa_anat_fingerprint):
                plog.info("Extracting taxa + lexicon mentions...")
                taxa_anat_files = _extract_taxa_and_lexicons(
                    chunks_file,
                    hash_dir,
                    taxonomy_db,
                    lexicons,
                    taxonomy_fingerprint=taxonomy_fingerprint,
                    lexicon_fingerprints=lexicon_fingerprints,
                )
                processing_summary["files_created"].extend(str(p) for p in taxa_anat_files)
                if taxa_anat_files:
                    processing_summary["processing_steps"].append("taxa_and_lexicon_extraction")

        # #188 — with pages dropped, `page` is a position in the subset, and
        # that is the number served to a client. Carry `source_page` beside
        # it so a figure is citable against the file the operator holds.
        # After every pass that rewrites figures.json, before the report
        # renders from it.
        if page_selection and (refresh_figures or "text_chunking" not in processing_summary["skipped_stages"]):
            with _stage(processing_summary, "source_page_mapping", logger_=plog, hash_dir=hash_dir):
                n = annotate_source_pages([figures_file, text_file, chunks_file],
                                          page_selection)
                plog.info("keeppages: mapped %d page number(s) back to the source", n)

        # Unlike ROI/caption materialization, this cheap report reads the
        # bibliographic header, so a metadata edit must refresh its title/year.
        with _stage(processing_summary, "figures_report", logger_=plog, hash_dir=hash_dir):
            plog.info("Generating figures report...")
            report_path = generate_figures_report(hash_dir)
            if report_path:
                processing_summary["files_created"].append(str(report_path))
                processing_summary["processing_steps"].append("figures_report")

        # Quality gates (#36) — informational silent-failure detectors.
        # Run after success so artifacts are populated. A failed gate
        # records a quality_flag in summary.json but does not fail the
        # paper; corpus_status.py (#40) rolls these up for review.
        with _stage(processing_summary, "quality_gates", logger_=plog, hash_dir=hash_dir,
                    input_fingerprint={"config": run_config_fingerprints["quality_gates"]}):
            qgs = _run_quality_gates(hash_dir)
            processing_summary["quality_flags"] = qgs
            if qgs:
                plog.warning(
                    "Quality gates flagged %d issue(s): %s",
                    len(qgs), ", ".join(g["gate"] for g in qgs),
                )
            processing_summary["processing_steps"].append("quality_gates")

        processing_summary["status"] = "success"

    except Exception as e:
        processing_summary["status"] = "error"
        processing_summary["errors"].append(str(e))
        plog.exception("Error processing PDF: %s", e)

    processing_summary["ended_at"] = _utcnow_iso()
    return processing_summary
