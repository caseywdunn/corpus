"""Pydantic v2 schema for the per-corpuscle config.yaml (#59).

Wraps the existing dict-based loader in :mod:`pipeline.config` with
field-level validation: missing required keys, wrong types, and
unknown enum values surface at startup with errors that point at
the exact key + value (e.g.,
``vision.backend must be one of {local, claude, none}, got 'claud'``)
rather than as ``KeyError`` halfway through Stage 1.

The dict-based ``CONFIG`` singleton in :mod:`pipeline.config` is left
in place so existing call sites (``CONFIG.get("ocr", {}).get(...)``)
keep working unchanged. The unified ``corpus`` CLI (#60) loads the
merged dict, validates it via :func:`validate_config`, and uses the
returned :class:`CorpuscleConfig` model for any new code paths;
legacy stage modules continue reading the dict.
"""
from __future__ import annotations

from pathlib import Path
from typing import List, Literal, Optional, Union

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    ValidationError,
    field_validator,
    model_validator,
)


# ---------------------------------------------------------------------------
# Per-corpuscle inputs (new in v0.3 — replace today's CLI flags).
# ---------------------------------------------------------------------------


class TaxonomyConfig(BaseModel):
    """External taxonomy source (#59)."""

    model_config = ConfigDict(extra="forbid")

    source: Optional[Literal["worms", "dwc", "dwca"]] = Field(
        default=None,
        description="Taxonomy source kind. None disables auto-build.",
    )
    root_id: Optional[Union[int, str]] = Field(
        default=None,
        description="Root for the subtree to ingest. For source='worms' "
        "this is an integer WoRMS AphiaID (required). For "
        "source='dwc' or 'dwca' it's a taxonID value as it appears in "
        "the archive — often a bare integer, but DwC-A snapshots from "
        "WoRMS use LSIDs like 'urn:lsid:marinespecies.org:taxname:1371'. "
        "Optional for dwc/dwca; omit to ingest the full archive.",
    )
    path: Optional[Path] = Field(
        default=None,
        description="Local DwC-A archive or DwC directory "
        "(required when source in {'dwc', 'dwca'}).",
    )


class FiguresConfig(BaseModel):
    """Figure panel-ROI detection settings (#102, supersedes the v0.5
    ``vision`` block).

    ``panel_detection`` selects which pass annotates multi-panel figure
    ROIs. Pass 3a (``ocr``) is the cheap CPU-only floor and the default
    — it self-gates to figures whose caption implies multiple panels, so
    it's near-free on single-panel figures. The ``vision-*`` modes run
    Pass 3b instead (open-weights VLM or the Anthropic API); ``off``
    disables panel-ROI detection entirely.
    """

    model_config = ConfigDict(extra="forbid")

    panel_detection: Literal["ocr", "vision-local", "vision-claude", "off"] = Field(
        default="ocr",
        description="ocr = OCR-driven panel ROIs (CPU, default floor); "
        "vision-local = open-weights VLM on CUDA/MPS; "
        "vision-claude = Anthropic API (needs ANTHROPIC_API_KEY); "
        "off = no panel-ROI detection.",
    )
    model: Optional[str] = Field(
        default=None,
        description="Override the per-backend default vision model "
        "(e.g. claude-sonnet-4-6-20251001); used only by the vision-* modes.",
    )
    producer_id: Optional[str] = Field(
        default=None,
        description="Operator-declared vision deployment identity. Change it "
        "when a remote alias or custom producer changes without a new model ID.",
    )
    resolution_mode: Literal["native", "fixed"] = Field(
        default="native",
        description="How saved figure resolution is chosen (#121). "
        "'native' (default) renders each figure at its source's native "
        "pixel density — a 600-dpi scan figure stays 600 dpi, a vector "
        "figure uses `vector_dpi` — so resolution tracks the source and "
        "varies per figure. 'fixed' renders every figure at the single "
        "`images_scale` instead. Changes invalidate Docling extraction and "
        "its downstream artifacts on the next corpus run; rebuild the bundle "
        "to publish the new figures.",
    )
    vector_dpi: float = Field(
        default=300.0,
        gt=0.0,
        le=1200.0,
        description="Native mode (#121): render DPI for vector figures, "
        "which have no native resolution. Default 300 (print-grade).",
    )
    max_dpi: Optional[float] = Field(
        default=None,
        gt=0.0,
        description="Native mode (#121): optional ceiling so a dense "
        "full-page scan figure doesn't render to a pathologically large "
        "PNG. Default: uncapped.",
    )
    vision_dtype: Literal["auto", "float32", "float16", "bfloat16"] = Field(
        default="auto",
        description="Weight dtype for the local VLM (#258). 'auto' is "
        "bfloat16 on CUDA and float32 elsewhere — today's behaviour, kept "
        "as the default because half precision on MPS has never actually "
        "been run: ~30.4 GB of weights for a 7B model against ~15.2 GB at "
        "bfloat16, which decides whether it fits a 32 GB Mac at all. Set "
        "float16 or bfloat16 on Apple Silicon to try it; float32 is "
        "correct on CPU. Also settable as CORPUS_VLM_DTYPE.",
    )
    max_pixels_long_side: Optional[int] = Field(
        default=3000, ge=64, le=100000,
        description="Ceiling on a saved figure's longest side, in pixels "
        "(#184). Distinct from max_dpi, which bounds render *density*: the "
        "byte mass is physically large plate pages at an ordinary 400 dpi, "
        "which no density cap reaches. Measured on 21,521 figures / 11.9 GiB, "
        "3000 px recovers 23% of figure bytes while costing the median "
        "panel-detected figure 0% — 95% of detected panels are already under "
        "it. null to disable.",
    )
    images_scale: float = Field(
        default=2.0,
        ge=1.0,
        le=8.0,
        description="Fixed mode (#121, resolution_mode: fixed): figure "
        "rasterization scale. Saved figure DPI = 72 * images_scale. "
        "1.0 = 72 dpi (pre-v0.6 default, grainy in print); 2.0 = 144 dpi; "
        "3.0 = 216; 4.0 = 288 (print-grade). Ignored in the default "
        "'native' mode.",
    )


class GrobidConfig(BaseModel):
    """Grobid metadata-extraction service (#59)."""

    model_config = ConfigDict(extra="forbid")

    url: str = Field(
        default="http://localhost:8070",
        description="Grobid service URL.",
    )
    disable: bool = Field(
        default=False,
        description="Disable Grobid-derived data even if reachable. Metadata "
        "refresh archives active TEI and keeps only BibTeX/filename fallback; "
        "reenabling retries extraction. A temporary outage instead preserves verified caches.",
    )
    # Grobid consolidation levels: 0 = off, 1 = look the record up in CrossRef.
    #
    # Header consolidation is on because it meaningfully improves per-paper
    # metadata. Citation consolidation is off, and that default is measured
    # rather than assumed — see the note in `pipeline/grobid_client.py`. On
    # this material it buys almost nothing: across four documents and 194
    # references it recovered six DOIs, for 1.4x to 2x the Grobid time. It is
    # exposed because the arithmetic depends on the corpus. A library of
    # modern papers, whose reference lists CrossRef actually holds, may find
    # it worth the round trips; a historical one will not.
    consolidate_header: int = Field(default=1, ge=0, le=2)
    consolidate_citations: int = Field(default=0, ge=0, le=2)
    producer_id: Optional[str] = Field(
        default=None, min_length=1,
        description="Operator-supplied identity for the Grobid image, models and "
        "service configuration (for example an image digest). Change it when "
        "custom models change without a service version change. Recorded, not remotely verified.",
    )


class BibliographyConfig(BaseModel):
    """Bibliography-build options (#59 / #64)."""

    model_config = ConfigDict(extra="forbid")

    enrich_bhl: bool = Field(
        default=False,
        description="Enrich pre-DOI references against the Biodiversity "
        "Heritage Library. Slow, rate-limited, network-dependent — opt-in.",
    )


class LicensingConfig(BaseModel):
    """Figure-licensing policy (#59 / #51)."""

    model_config = ConfigDict(extra="forbid")

    pd_cutoff_years: int = Field(
        default=95,
        ge=0,
        description="Public-domain cutoff in years before the current year. "
        "Default 95 is the US copyright rule; configurable per corpuscle.",
    )


# ---------------------------------------------------------------------------
# System-wide tuning blocks (carried over from today's _DEFAULT_CONFIG).
# ---------------------------------------------------------------------------


class OcrConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    optimize_level: int = Field(default=2, ge=0, le=3)
    ocr_languages_default: List[str] = Field(
        default_factory=lambda: [
            "eng", "deu", "deu_latf", "fra", "rus", "lat",
            "spa", "por", "chi_sim", "chi_tra", "jpn", "ell", "kor",
        ]
    )
    gibberish_threshold: float = Field(default=0.65, ge=0.0, le=1.0)
    visual_script_gibberish_min: float = Field(default=0.40, ge=0.0, le=1.0)
    # Share of unmappable glyph indices above which the text layer is
    # treated as absent rather than noisy. See
    # pipeline/scan.py `_unmappable_char_fraction`.
    unmappable_char_max: float = Field(default=0.05, ge=0.0, le=1.0)
    # Per-page --tesseract-timeout. Generous on purpose: a timeout here
    # silently blanks the page. See pipeline/scan.py prepare_pdf.
    tesseract_page_timeout: int = Field(default=900, gt=0)
    # Re-OCR pages that are raster scans even when they already carry a
    # text layer of unknown provenance. See pipeline/scan.py
    # `_scanned_page_fraction`.
    reocr_scanned_text_layers: bool = True
    scan_page_fraction_min: float = Field(default=0.40, ge=0.0, le=1.0)
    # OCR a small sample to identify the language before the full pass,
    # instead of guessing from an untrusted text layer. See
    # pipeline/scan.py `_probe_language_by_ocr`.
    probe_language_by_ocr: bool = True
    probe_language_min_confidence: float = Field(default=0.85, ge=0.0, le=1.0)
    probe_max_languages: int = Field(default=3, ge=1, le=10)
    probe_max_gibberish: float = Field(default=0.50, ge=0.0, le=1.0)
    probe_dpi: int = Field(default=300, ge=72, le=600)
    probe_sample_pages: int = Field(default=5, ge=1, le=25)
    # None = derive from the allocation this process is actually running
    # inside — SLURM env, affinity mask, cgroup quota, then the machine —
    # and from the memory those same sources allow. See
    # pipeline.scan._resolve_ocr_jobs; deriving it from the *host* is how
    # #254 blanked ~9.5% of a cluster build. An explicit value is honoured
    # verbatim, including one larger than the derived cap — an operator who
    # knows their pages are light should be able to say so (#209).
    jobs: Optional[int] = Field(default=None, ge=1, le=256)


class ComputeConfig(BaseModel):
    """Which accelerator the ML stages run on (#198).

    ``auto`` checks that the visible GPU's compute capability is one this
    torch build actually ships kernels for, which plain availability does not
    — a GPU too old for the pinned torch fails every kernel launch rather
    than falling back. Pin ``cpu`` to take the decision out of play entirely;
    a pinned value is honoured verbatim.

    ``require`` resolves exactly as ``auto`` does but fails instead of
    falling back (#270). Use it wherever a GPU has been paid for: inside a
    scheduler allocation, CPU is not a degraded success. A 2026-08-31 embed
    job resolved to CPU on an allocated RTX 5000 Ada, logged one WARNING,
    ran 181 of 1,775 documents in 75 minutes against a 4-hour wall, and was
    cancelled by the cluster's 0%-GPU-utilization policy — a held GPU, a
    policy strike, and a resubmission, all from a run that looked healthy.
    Note pinning ``cuda`` is *not* a way to say this: it disables the
    capability check rather than enforcing it, so the operator gets raw
    per-launch `no kernel image` errors instead of one clear diagnosis.
    """

    model_config = ConfigDict(extra="forbid")

    accelerator: Literal["auto", "cpu", "cuda", "mps", "require"] = Field(
        default="auto",
        description="Device for docling layout/table models and embeddings. "
                    "'require' fails rather than falling back to CPU.",
    )
    # docling's AcceleratorOptions.num_threads, which is independent of
    # OMP_NUM_THREADS and defaults to 4. None leaves docling's default
    # alone. Lives here rather than under `docling` because it configures
    # the accelerator, which is what this block is (#182).
    num_threads: Optional[int] = Field(default=None, ge=1, le=256)


class LoggingConfig(BaseModel):
    """Run-log behaviour (#170).

    During docling layout analysis the run log goes silent for minutes —
    measured 3m20s on a 27-page scan, far longer on the 314-page Totton
    monograph — and the last line before the gap is a docling banner, so
    a reader tailing `run.log` cannot tell working from hung. More
    pressing since v1.0 re-OCRs scans rather than trusting their text
    layers: 31 of 35 papers in the smoke corpus now OCR where 4 did.

    ``0`` disables the heartbeat. The first beat lands one interval in,
    so a fast stage stays silent at any setting.
    """

    model_config = ConfigDict(extra="forbid")

    heartbeat_seconds: float = Field(default=60.0, ge=0.0, le=3600.0)


class DoclingConfig(BaseModel):
    """Bounds on what docling's extraction holds in memory at once (#182).

    Extraction is where a build's memory actually goes, and every one of
    these was left at docling's default — so there was no way to bound a
    build's footprint from configuration at all. On a 12-core / 32 GB
    CPU-only host, 7 concurrent `--only extract` workers put three docling
    processes in flight at once, one of them on a 314-page scan, and the
    build died mid-stage with `oom_kill 2` in /proc/vmstat and no error in
    any worker log. Dropping to 4 workers removed the symptom, but nothing
    in the product said so.

    ``None`` means "leave docling's own default alone", which is the
    behaviour every build had before these existed. Setting them is opt-in
    tuning, not a new default: picking numbers here for everyone would be
    guessing at hardware we cannot see.

    A cgroup cap is still the outer bound and belongs alongside these
    rather than instead of them — see INSTALL.md. `MemoryHigh` throttles
    by reclaim and only `MemoryMax` kills, so a capped build is squeezed
    first and any kill lands inside its own cgroup instead of on a
    bystander process.
    """

    model_config = ConfigDict(extra="forbid")

    # Pages buffered in flight. docling's default is 100, which on a
    # 314-page scan means most of the document can be resident at once.
    queue_max_size: Optional[int] = Field(default=None, ge=1, le=1000)
    layout_batch_size: Optional[int] = Field(default=None, ge=1, le=64)
    ocr_batch_size: Optional[int] = Field(default=None, ge=1, le=64)
    table_batch_size: Optional[int] = Field(default=None, ge=1, le=64)
    # Per-document wall clock inside docling. Distinct from
    # `stage_timeouts.docling`, which the pipeline enforces from outside:
    # this one lets docling stop itself and return what it has.
    document_timeout: Optional[float] = Field(default=None, gt=0)


class EmbeddingsConfig(BaseModel):
    """Embedding batch size (#182).

    `LocalBackend` has taken a `batch_size` since it was written and its
    docstring described it as the tuning lever for memory, but nothing
    could reach it: `get_embedder()` forwards `**kwargs` and its only
    caller built those from `--device` alone. So the documented knob was
    unreachable from config, CLI and environment alike.

    Worth knowing before reaching for it: on the 314-page monograph
    (1,009 chunks) embedding peaked at 3.71 GB RSS, so it was *not* the
    cause of the OOM that motivated this — the 11.7 GB `VmPeak` is
    torch's reserved address space, not resident memory. Extraction is
    where the pressure was. This exists because an unreachable documented
    knob is its own defect, and because a GPU with less memory than the
    host will want it.
    """

    model_config = ConfigDict(extra="forbid")

    batch_size: Optional[int] = Field(default=None, ge=1, le=1024)


class ChunkingConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    max_tokens: int = Field(default=8191, gt=0)


class StageTimeoutsConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    # Effective OCR cap is max(ocr, ocr_per_page * pages) — not scaled by
    # pack count, since ocr_per_page is already the worst-case (7-pack)
    # rate. See pipeline/scan.py `_ocr_timeout_for`.
    scan_detection: int = Field(default=600, gt=0)
    figure_pass3a_rois: int = Field(default=1800, gt=0)
    ocr: int = Field(default=1800, gt=0)
    ocr_per_page: int = Field(default=30, gt=0)
    grobid: int = Field(default=300, gt=0)
    docling: int = Field(default=600, gt=0)
    vision_pass: int = Field(default=600, gt=0)


class HugeDocumentConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    max_pages: int = Field(default=5000, gt=0)


class QualityGatesConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    empty_text_min_chars: int = Field(default=500, ge=0)
    min_chars_per_page: int = Field(default=200, ge=0)
    max_gibberish_score: float = Field(default=0.5, ge=0.0, le=1.0)
    zero_refs_min_pages: int = Field(default=5, ge=0)
    min_median_chunk_chars: int = Field(default=50, ge=0)
    min_figure_mean_intensity: float = Field(default=10, ge=0.0)
    max_figures_sampled: int = Field(default=50, gt=0)


# ---------------------------------------------------------------------------
# Top-level corpuscle config.
# ---------------------------------------------------------------------------


class CorpuscleConfig(BaseModel):
    """The full config.yaml for one corpuscle directory.

    All per-corpuscle inputs (input_pdfs, bib, lexicon, taxonomy, ...)
    fold in here, replacing the long CLI flag lists today's pipeline
    carries. System-wide tuning blocks (ocr, chunking, ...) keep their
    v0.2 shape.
    """

    model_config = ConfigDict(extra="forbid")

    # Per-corpuscle inputs (new in v0.3).
    input_pdfs: Optional[Path] = Field(
        default=None,
        description="Directory of PDFs to process (recursively walked). "
        "Required for `corpus run`; resolved relative to this config "
        "file's directory (#61 path resolution). Glob expansion is "
        "not currently supported — point at a directory.",
    )
    output_dir: Path = Field(
        default=Path("./output"),
        description="Per-corpuscle artifact tree (per-paper directories, "
        "cross-paper SQLite DBs, LanceDB index). Resolved relative to "
        "the config file.",
    )
    bib: Optional[Path] = Field(
        default=None,
        description="Curated BibTeX file (overrides Grobid header parse "
        "for matching PDFs).",
    )
    lexicon: Optional[Path] = Field(
        default=None,
        description="Multi-category lexicon YAML (anatomy, biogeography, "
        "...). Each category emits its own <hash>/<category>.json artifact.",
    )

    taxonomy: TaxonomyConfig = Field(default_factory=TaxonomyConfig)
    figures: FiguresConfig = Field(default_factory=FiguresConfig)
    grobid: GrobidConfig = Field(default_factory=GrobidConfig)
    bibliography: BibliographyConfig = Field(default_factory=BibliographyConfig)
    licensing: LicensingConfig = Field(default_factory=LicensingConfig)

    # System-wide tuning blocks (carried from v0.2 _DEFAULT_CONFIG).
    ocr: OcrConfig = Field(default_factory=OcrConfig)
    compute: ComputeConfig = Field(default_factory=ComputeConfig)
    docling: DoclingConfig = Field(default_factory=DoclingConfig)
    logging: LoggingConfig = Field(default_factory=LoggingConfig)
    embeddings: EmbeddingsConfig = Field(default_factory=EmbeddingsConfig)
    chunking: ChunkingConfig = Field(default_factory=ChunkingConfig)
    stage_timeouts: StageTimeoutsConfig = Field(default_factory=StageTimeoutsConfig)
    huge_document: HugeDocumentConfig = Field(default_factory=HugeDocumentConfig)
    quality_gates: QualityGatesConfig = Field(default_factory=QualityGatesConfig)

    @model_validator(mode="before")
    @classmethod
    def _reject_legacy_vision_block(cls, data):
        """The v0.5 ``vision:`` block was renamed to ``figures:`` in v0.6
        (#102). Fail loud with the mapping rather than letting
        ``extra=forbid`` emit a bare "unexpected field" error."""
        if isinstance(data, dict) and "vision" in data:
            raise ValueError(
                "the `vision:` config block was replaced by `figures:` in "
                "v0.6 (#102). Rename it and map `vision.backend` → "
                "`figures.panel_detection`: none → `off` (or `ocr` for the "
                "new CPU OCR-panel floor), local → `vision-local`, claude → "
                "`vision-claude`. Move `vision.model` → `figures.model`."
            )
        return data

    @field_validator("taxonomy")
    @classmethod
    def _taxonomy_consistent(cls, v: TaxonomyConfig) -> TaxonomyConfig:
        if v.source == "worms" and v.root_id is None:
            raise ValueError(
                "taxonomy.root_id is required when taxonomy.source = 'worms'"
            )
        if v.source in {"dwc", "dwca"} and v.path is None:
            raise ValueError(
                f"taxonomy.path is required when taxonomy.source = {v.source!r}"
            )
        return v


def validate_config(merged: dict) -> CorpuscleConfig:
    """Validate a merged config dict against :class:`CorpuscleConfig`.

    Field-level errors point at the exact key + value (e.g.,
    ``vision.backend  Input should be 'local', 'claude' or 'none'``).
    Caller decides how to surface the ValidationError — `corpus check`
    pretty-prints it; library-internal callers can let it propagate.
    """
    return CorpuscleConfig.model_validate(merged)


__all__ = [
    "BibliographyConfig",
    "ChunkingConfig",
    "CorpuscleConfig",
    "FiguresConfig",
    "GrobidConfig",
    "HugeDocumentConfig",
    "LicensingConfig",
    "OcrConfig",
    "QualityGatesConfig",
    "StageTimeoutsConfig",
    "TaxonomyConfig",
    "ValidationError",
    "validate_config",
]
