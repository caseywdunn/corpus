# corpus

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19964909.svg)](https://doi.org/10.5281/zenodo.19964909)
[![T0 lint + unit](https://github.com/caseywdunn/corpus/actions/workflows/lint.yml/badge.svg?branch=main)](https://github.com/caseywdunn/corpus/actions/workflows/lint.yml?query=branch%3Amain)
[![T1/T2 integration](https://github.com/caseywdunn/corpus/actions/workflows/integration.yml/badge.svg?branch=main)](https://github.com/caseywdunn/corpus/actions/workflows/integration.yml?query=branch%3Amain)

## Citing corpus

If you use corpus, please cite:

> Church, S. H., Mańko, M. K., Zapata, F., & Dunn, C. W. (2026). Extracting AI agent-accessible data from biodiversity literature with corpus. *Current Biology*, 36(19), R1019–R1020. <https://doi.org/10.1016/j.cub.2026.08.019>

To cite a specific software version, use the Zenodo DOI [10.5281/zenodo.19964909](https://doi.org/10.5281/zenodo.19964909).

## What corpus does

Think of corpus as an interface between a body of scientific literature and a Large Language Model (LLM) like Claude (Anthropic). LLMs absorb broad knowledge during training but lack granular detail on specific scientific topics. Corpus supplies that detail from a literature collection of your choice, so the model can answer questions grounded in the papers themselves rather than its training data alone.

The workflow turns a folder of PDFs — born-digital articles alongside centuries-old scans in multiple languages — into a queryable knowledge base, exposed over the [Model Context Protocol (MCP)](https://modelcontextprotocol.io/). MCP is the open standard that LLM clients (Claude Desktop, Claude Code, claude.ai web, Cursor) use to reach external data. The primary target is taxonomic literature.

Corpus itself is general-purpose — not tied to any group of organisms. You aim it at your PDFs and build a **corpuscle**: a self-contained MCP server for one group (siphonophores, drosophila, ferns, …). Run a corpuscle locally for your own work, or deploy it on a server so colleagues can connect. We build corpuscles on an HPC cluster and host public servers on [Amazon Web Services (AWS)](https://aws.amazon.com/).

### Implementation

Corpus reads a folder of PDFs and produces a knowledge base built around: **taxa, figures, bibliographies, and the cross-paper relationships between them**. It handles several tasks:

- **OCR for old scans** — including 19th-century German Fraktur and other historical typefaces, with per-paper language detection.
- **Figure extraction** — every plate, photograph, and line drawing pulled out with its caption, then linked to taxonomy and anatomy by matching the caption against the Darwin Core synonymy graph and the anatomy lexicon. An optional vision-language model additionally detects multi-panel structure and compound plates.
- **Bibliography parsing and reconciliation** — references inside each paper are deduplicated across the whole corpus, so, for example, "Totton and Bargmann 1965" is one entity even when twenty papers cite it differently.
- **Taxonomy linking** — every species mention is matched against a [Darwin Core](https://dwc.tdwg.org/) taxonomy with full synonymy, so a question about *Apolemia uvaria* finds papers that only ever called it *Stephanomia uvaria*.

The output is a per-paper artifact tree plus cross-paper databases. You query it through an **MCP server** (`corpus serve`, backed by [mcpsrv/](mcpsrv/)) that any [MCP](https://modelcontextprotocol.io/) client (Claude Desktop, Claude Code, claude.ai web) can connect to — so "show me every figure of *Nanomia bijuga* nectophores in the corpus" becomes something you ask in chat instead of grep across a hard drive. The server is a read-only view over the per-paper artifacts, so re-running the pipeline is the only way new data reaches the tools.

The boundary is deliberate: curation edits the source library; the build does
OCR, extraction, reconciliation and embedding; the server performs bounded
queries over an immutable bundle; and the client turns those responses into a
deliverable. Expensive or corpus-mutating work does not happen in the running
server. [The architecture overview](dev_docs/OVERVIEW.md#execution-planes-and-data-ownership)
defines these execution planes and the few bounded serve-time exceptions.

### Example uses

- *"List every valid* Apolemia *species and for each list the papers that discuss them."*
- *"Show the bibliography of Pugh 1997 and mark which cited works are also in the corpus."*
- *"Give me every figure showing nectophore morphology in* Nanomia bijuga *."*
- *"What are the most-cited papers that aren't currently in the corpus?"*
- *"Summarize what the corpus says about pneumatophore structure."*
- *"Translate the diagnosis of* Forskalia edwardsii *from Haeckel 1888 (German) into English."*
- *"Write a PDF report with LaTeX showing all nectophore images for* Nanomia*."*

The full tool surface is in [dev_docs/MCP_TOOLS.md](dev_docs/MCP_TOOLS.md); it is frozen as of 1.0 under [dev_docs/API_STABILITY.md](dev_docs/API_STABILITY.md).

## What you bring

### A body of pdfs (required)

A directory of PDFs is the only required input. They can be any mix of born-digital papers and scanned older literature — the pipeline handles both. Two practical points:

- **Quality matters.** Clean high-resolution scans produce dramatically better OCR and figure extraction than re-scans of photocopies. For born-digital papers, the original publisher PDF beats any downstream export.
- **Filename convention.** Name files `<Surname><Year>.pdf` (e.g., `Totton1965a.pdf`). The bibliography reconciler uses this filename as a fallback when Grobid mis-parses the paper reference.

### Bibliographic data for pdfs (optional)

Grobid extracts metadata (authors, title, year, journal) from each PDF's header, but it gets confused on older scans and unusual layouts. If you have a curated BibTeX file, pass it with `--bib` and it overrides Grobid for any paper that an entry references via its `file = {...}` field:

```bibtex
@article{Totton1965a,
  author  = {Totton, A. K.},
  title   = {A Synopsis of the Siphonophora},
  year    = {1965},
  journal = {British Museum (Natural History)},
  file    = {Totton1965a.pdf},
}
```

```yaml
# in your corpus project's config.yaml
bib: ./references.bib
```

Matching is on the basename (case-insensitive), so the `file` value can be a bare filename or a full path. This is the cleanest way to get accurate per-paper metadata where you've already curated references for your own writing.

Because entries are already keyed to individual PDFs, the `.bib` is also where a few *per-paper operator directives* live — settings that aren't bibliographic facts but do need to be stated one paper at a time:

| Field | Effect |
|---|---|
| `license`, `licenseurl` | Figure licensing for the served bundle — see [dev_docs/LICENSING.md](dev_docs/LICENSING.md) |
| `serve`, `servereason` | Exclude a paper from the served bundle — see [dev_docs/QC.md](dev_docs/QC.md) |
| `ocrlang` | Pin which Tesseract packs OCR this paper |
| `ocrmode` | Force OCR for this paper and select `force`, `redo`, or `skip-text` |
| `doclang`, `pagemap` | Record what the paper *is* and how the scan is put together — read by nothing |
| `keeppages` | Which physical pages of the file are the paper |

`ocrlang` is the escape hatch for a paper whose language the pipeline gets confidently wrong. Language detection normally does the right thing, but when it doesn't there is otherwise no way to correct one document — the corpus-wide `ocr.ocr_languages_default` is only consulted when detection finds nothing at all, which a confident-but-wrong detection never reaches.

```bibtex
@article{Koufos_Perdikis2017,
  title   = {...},
  file    = {Koufos_Perdikis2017.pdf},
  ocrlang = {ell+eng},
}
```

**Before writing one, read [dev_docs/OCR_LANGUAGES.md](dev_docs/OCR_LANGUAGES.md).** Measured against the gold set, pinning is not automatically better than letting detection decide — on 23 of 35 documents the two agreed within 0.005 — and a single-pack pin is strictly *narrower* than no pin at all, because corpus appends `eng` when it composes a list itself and never to a pin. That page says when a pin earns its keep and what to put in it.

Write Tesseract pack names joined by `+` — the same spelling ocrmypdf's `-l` uses, and the same string the run log prints as `langs=`. They are pack names, not ISO codes: `deu`, `fra`, `ell`, not `de`, `fr`, `el`. Run `tesseract --list-langs` to see what's installed. Names that aren't installed are dropped with a warning rather than passed through, and if none survive the tag is ignored and detection decides as usual.

If you generate the bib from a script and hold each document's language as a tag rather than as pack names, `pipeline.scan.bcp47_to_tesseract` does the translation — `"de-Latf"` to `["deu_latf", "deu"]`, `"zh-Hant"` to `["chi_tra"]`, `"grc"` to `["grc"]`. It is public so that a library's tooling doesn't have to keep its own copy of the table and watch it drift from this one.

The tag pins language packs only — it does not force OCR, so adding it to a
genuinely born-digital paper changes nothing. `scan_detection.json` records
`ocrlang_applied: false` when a valid pin was not consumed by an OCR run.

When the mode decision is the problem rather than the language, use the
separate `ocrmode` escape hatch:

```bibtex
@article{LegacySymbolicFontPaper,
  file    = {LegacySymbolicFontPaper.pdf},
  ocrlang = {ell+eng},
  ocrmode = {force},
}
```

`force` discards every existing text layer and OCRs the rendered pages;
`redo` replaces text OCRmyPDF recognizes as prior OCR while preserving
genuine digital text; `skip-text` OCRs only pages with no text objects. The
last mode is intentionally explicit because even a publisher stamp can make a
content page count as having text. An `ocrmode` directive always makes OCR run,
including when detection called the document born-digital; an unknown value is
recorded and ignored with a warning. Adding, changing, or removing either OCR
directive invalidates every stage derived from that paper's processed PDF on
the next `corpus run`; papers you did not touch remain resumable.

**Vertically-set CJK is detected automatically, and `ocrlang` overrides it.** Tesseract ships separate models for vertical text — `jpn_vert`, `chi_sim_vert`, `chi_tra_vert`, `kor_vert` — and a vertically-set document read by a horizontal model loses about half its words. Measured on a 1911 Japanese monograph against a hand transcription of the same pages:

| packs | horizontal Japanese | vertical Japanese |
|---|---|---|
| `jpn` (what detection picks) | **0.75** | 0.25 |
| `jpn_vert` | 0.21 | **0.57** |
| `jpn_vert+jpn` | — | 0.19 |

Numbers are the fraction of the words actually printed on the page that the pipeline recovered.

Two things to take from that table. Using `jpn_vert` on a vertically-set document **more than doubles** what is recovered. And **never use both** — the union scores worse than either pack alone, because the two models compete for the same glyphs. That is the opposite of how the Fraktur packs behave, where `deu+deu_latf` together is the right answer.

When detection resolves a CJK pack, corpus rasterises a sample of the document's *scanned* pages and measures which way the text lines run, then swaps in the `_vert` counterpart on a majority vote. Born-digital pages don't vote: `--redo-ocr` preserves their existing text, so no pack ever touches them, and letting an English typescript bound in front of a Japanese scan decide the Japanese pages' model is how the choice went wrong before. The verdict is recorded as `vertical_cjk` in the document's `scan_detection.json`.

`ocrmypdf` takes one pack list per document, so one choice has to serve the whole file. Pin `ocrlang` when you disagree with the one made — a mixed volume where the sample landed on the wrong side, or a host where the vertical pack isn't installed:

```bibtex
@article{Kawamura1911a,
  file    = {Kawamura1911a.pdf},
  ocrlang = {jpn_vert},
}
```

### Recording what a document is: `doclang` and `pagemap`

`ocrlang` says what to *do*; these two say what the paper *is*. Both are read by nothing — not by any stage, not by any fingerprint — so they exist purely as the curator's record, and correcting one never reprocesses a document.

```bibtex
@article{Stepanjants1970,
  file      = {Stepanjants1970.pdf},
  doclang   = {ru},
  pagemap   = {1--2 BHL wrapper; 3--20 Russian original;
               21--40 English translation; 41--43 blank},
  ocrlang   = {rus+eng},
}
```

`doclang` is a [BCP-47](https://www.rfc-editor.org/info/bcp47) language tag. BCP-47 rather than a plain ISO code because it is the only vocabulary that can say what a scanned library needs to say: `de-Latf` is *German set in Fraktur*, which decides whether the paper OCRs to text or to whitespace, and which language detection cannot express at all — langdetect can only ever say `de`. Likewise `zh-Hant` against `zh-Hans`, and `grc` for Ancient Greek, which has no two-letter code. Bare codes like `ru` are already valid tags, so nothing forces you to be more specific than you are sure of.

To turn a tag into pack names, `pipeline.scan.bcp47_to_tesseract` is public — `"de-Latf"` gives `["deu_latf", "deu"]`. Writing the result into `ocrlang` is a deliberate extra step rather than something the build does for you: `ocrlang` is fingerprinted, and if it were derived at run time then improving the mapping table would change what `-l` the log reports without invalidating any document's existing OCR.

`pagemap` is free text, never parsed. It exists so that a page-range directive is reviewable — a bare range tells the next reader nothing about whether pages 1–2 were a scanner wrapper, a blank verso, or a mistake.

### Trimming a scan to the paper: `keeppages`

A PDF in a scanned library is frequently not just the paper. Library cover sheets and colour calibration targets get prepended by the digitiser; a Russian original is bound in front of its English translation; runs of blank versos pad the plates. The costs compound rather than add — scan detection samples pages to choose the OCR mode *and* the language pack, so forty pages of scanner filler ahead of the body decide how the body is read; then OCR pays full price for the filler, and a calibration target becomes a figure.

```bibtex
@article{Stepanjants1970,
  file      = {Stepanjants1970.pdf},
  pages     = {41--118},
  keeppages = {3--20},
  ocrlang   = {rus+eng},
}
```

**These are physical, 1-based positions in the file — never printed page numbers.** The printed number is often absent, wrong, or restarts mid-volume, and on the documents this feature targets it is precisely the front matter that has none. The two page fields above will routinely disagree, and that is correct rather than a data error: `pages` is where the article sits in its journal, `keeppages` is where it sits in the scan.

Format follows BibTeX page conventions — `--` for a range, commas between terms, singles and ranges mixed freely, and a trailing `--` for "to the end":

```
keeppages = {2,4,8--20,22--40,55}
keeppages = {40--}
```

The selection is normalised to a sorted, deduplicated set, so `{40--50,10--20}` is not a way to reorder a document. A range running past the last page is clamped with a warning rather than failing; a range that can't be parsed at all is an error, because silently keeping every page would look exactly like success.

It applies **before** scan detection, so detection, OCR, chunking and figure extraction all see only the selected pages. That also makes it the supported way to bring an oversized bound volume into scope — the huge-document gate counts the selection, not the file.

**Page numbers after a selection.** `page` in `figures.json` and `text.json` is a position in the *subset*, because that is what indexes the artifacts on disk. Alongside it, `source_page` gives the position in the original file, so a served figure stays citable against the PDF you hold. The resolved selection is recorded in `scan_detection.json` as `keeppages_selected`, which is itself the complete map — subset page *i* is `keeppages_selected[i-1]`.

Editing `keeppages` re-runs OCR and everything downstream of it for that paper, since the change alters what the document is.

### External taxonomic data (optional)

The taxonomy database (`taxonomy.sqlite`) is a [Darwin Core](https://dwc.tdwg.org/) snapshot that drives synonymy resolution — the layer that lets a question about *Apolemia uvaria* find papers that only ever wrote *Stephanomia uvaria*. The first `corpus run` builds it from the configured source. Local `dwc` / `dwca` source bytes and settings are fingerprinted, so a changed source replaces the snapshot on the next run; an unchanged source is reused. A `worms` snapshot stays deliberately pinned until `--force-rebuild-taxonomy`, because checking whether a live remote subtree changed would itself require walking the service.

The `taxonomy:` block in `config.yaml` picks the source. The bundled template ships it commented out — opt in by uncommenting and choosing one of:

```yaml
# WoRMS — marine groups. Fetches an AphiaID subtree from the World
# Register of Marine Species. Look up your group at marinespecies.org.
taxonomy:
  source: worms
  root_id: 1371       # Siphonophorae order (example)

# Darwin Core Archive — non-marine groups. Pull a DwC-A .zip from
# GBIF / ITIS / Catalogue of Life and point at it locally.
taxonomy:
  source: dwca
  path: ./dwca.zip

# Darwin Core directory — rare, an already-unzipped DwC tree.
taxonomy:
  source: dwc
  path: ./dwc/
```

| Source | What it is | When to use |
| --- | --- | --- |
| `worms` | [WoRMS](https://www.marinespecies.org/) subtree fetched by AphiaID | Marine taxa (siphonophores, copepods, fish, ...) |
| `dwca` | [Darwin Core Archive](https://dwc.tdwg.org/text/) `.zip` from [GBIF](https://www.gbif.org/), [ITIS](https://www.itis.gov/), [Catalogue of Life](https://www.catalogueoflife.org/), [World Flora Online](https://zenodo.org/records/18007552) (plants) | Anything else; the broad default |
| `dwc` | Directory of Darwin Core `.tsv` files | An already-unzipped DwC tree |

Or invoke the ingester directly without `corpus run`: `corpus taxonomy ingest --source dwca --input path/to/dwca.zip` (equivalent to `python -m pipeline.taxonomy_ingest <output_dir>`).

The inverse — dumping a corpus's built taxonomy back out as a DwC-A — is `corpus taxonomy export -o taxonomy.zip`. Use it to share a taxonomy snapshot without forcing the recipient to walk WoRMS again, or to commit a small fixture into a downstream repo so CI exercises the `dwca` ingest path without network calls. The round-trip property: `corpus taxonomy ingest --source dwca --input <export.zip>` recovers the same `taxa` row set as the source SQLite.

**`source: worms` needs outbound internet**, because it walks the WoRMS REST API. Don't do that from inside a batch array — every task would walk the API independently, and on a network-restricted cluster they'd all fail. Build the snapshot once and switch to a local source for the runs, which is faster, kinder to WoRMS, and version-pinned rather than tracking a moving upstream:

```bash
# Once, up front:
corpus taxonomy ingest --source worms --root-id 1371
corpus taxonomy export -o taxonomy.zip

# Then in config.yaml, for every subsequent (possibly offline) run:
taxonomy:
  source: dwca
  path: ./taxonomy.zip
```

This is the path the bundled demo uses, which is why the demo's first run doesn't touch the network for taxonomy. Since v1.0, a run that configures `taxonomy:` but finds no snapshot **fails loudly** instead of proceeding with taxon extraction silently skipped — the earlier behavior put an entire production corpus through a run with empty `taxa.json` before anyone noticed ([#139](https://github.com/caseywdunn/corpus/issues/139)). `corpus check` reports the same condition as a pre-flight warning.

**Without a `taxonomy:` block** the pipeline still extracts taxon mentions from text — you only lose the synonymy graph that links historical names to current valid names. The default template ships with the block commented out, so leaving it alone is the no-taxonomy path, and no run will fail for a missing snapshot.

### Lexicons (optional)

A lexicon is a small YAML file listing terms you want tagged in figure captions and chunk text. Top-level keys are categories (e.g. `anatomy:`, `biogeography:`, `methods:`); each value is a flat term-to-metadata map. See [demo/lexicon.yaml](demo/lexicon.yaml) for a worked example with siphonophore anatomy (*nectophore*, *pneumatophore*, *gastrozooid* …).

```yaml
anatomy:
  nectophore:
    synonyms: [nectophores, swimming bell]
    translations: {de: [Schwimmglocke]}
biogeography:
  pelagic:
    synonyms: [open water]
```

Set `lexicon: ./lexicon.yaml` in your corpuscle's `config.yaml`. Each category emits its own `<hash>/<category>.json` artifact. Editing the lexicon re-runs the annotation stage only — extraction, OCR, metadata and embeddings all stay cached (implicit resume; #60 dropped the `--resume` flag), so a lexicon edit is cheap to iterate on. Note the re-run covers **every** category and `taxa.json`, not just the section you edited: each artifact carries its own per-category fingerprint for attribution, but the resume gate holds all categories in one value.

Without a `lexicon:` entry, lexicon extraction is skipped entirely. Like `bib:`, the lexicon is an input you maintain alongside your literature, not something the tool ships.

### Instructions for the LLM (optional)

Put `instructions.md` in the **project root**, beside `config.yaml`. Its
contents land in every chat session against the corpus. `corpus run` copies it
into the configured build directory before creating the served bundle, so the
instructions travel with both forms of the corpus. The MCP server returns them
in `InitializeResult.instructions`, and well-behaved clients (Claude Desktop,
Claude Code) inject them into the LLM's context at session start.

Use it for per-corpus nudges that no taxonomy or lexicon entry can express — see [demo/instructions.md](demo/instructions.md) for a worked example, which (among other things) tells the model that *Velella* and *Porpita* are not siphonophores even when older literature lumps them in.

Override the copied bundle instructions with `--instructions <path>` when
starting the MCP server. If the file is absent, only corpus's packaged default
instructions are sent.

## Computational requirements

- **Disk.** Budget ~15 GB before a single PDF is processed: the conda env is ~8 GB (torch and its CUDA wheels dominate) and the models are another ~5 GB (docling layout + TableFormer + BGE-M3, fetched once by `corpus prefetch` or on the first run). On top of that, the corpuscle itself runs several times the size of the original PDFs. The env and models dominate for a small corpus; the corpuscle dominates past a few hundred papers.
- **CPU vs. GPU.** Stage 1 (OCR, layout, Grobid, chunking, annotation) is CPU-bound and parallelizes well across PDFs. Stage 2 (BGE-M3 embeddings) and the optional vision pass (Qwen2.5-VL-7B figure tagging) are GPU-accelerated; embeddings still run on CPU but slowly, and the local vision backend needs a GPU to be usable. A Claude API vision backend is also available — costs API credits but runs anywhere.
- **Scale.** A few dozen PDFs run on a laptop in a couple of hours. A few thousand benefit from an HPC cluster — we use Yale's Bouchet, runbook in [dev_docs/BOUCHET.md](dev_docs/BOUCHET.md).
- **MCP client.** The query interface is MCP, so you'll need a client that speaks it (Claude Desktop, Claude Code, claude.ai web with custom connectors, Cursor, Continue). Most require an Anthropic subscription.
- **Remote deployment.** Serving the corpus to others over the network requires a server. The reference deploy is AWS (EC2 instances behind a shared Application Load Balancer), but any host with Python and an open port works. See [Deploying MCP server remotely](#deploying-mcp-server-remotely) below.

## Corpuscle paths

A *corpuscle* is one configured corpus instance — siphonophores, drosophila,
or whatever group you're working on. Three directories have distinct roles:

| Term | Contains | Ownership |
| --- | --- | --- |
| **Project root** | `config.yaml`, source `instructions.md`, and usually relative links to PDFs, BibTeX, lexicons and taxonomy inputs | User-maintained inputs and configuration |
| **Build directory** | The path selected by `output_dir`; per-paper artifacts, databases, embeddings and copied instructions | Mutable, resumable pipeline output |
| **Served bundle** | `<output_dir>/corpus_bundle/` by default; only the audited files needed by the MCP server | Immutable deployable artifact |

The project root and build directory may coincide (`output_dir: .`), but the
default scaffold and demo keep generated output under `./output/`.

**Path fields expand `~` and `$VARS`**, which is how one `config.yaml` works on
a laptop and a cluster without editing. That matters most for `output_dir`: a
build directory is derived data several times the size of its sources, so it
usually belongs outside the project root — and definitely outside a git
checkout, where it turns a repo into gigabytes of regenerable output.

```bash
export CORPUS_DATA=/where/you/keep/data    # your choice — corpus has no default
```

```yaml
output_dir: $CORPUS_DATA/corpuscles/mygroup_20260913-1400
```

A layout that keeps sources and derived data apart, offered as a suggestion and
nothing more — corpus never creates any of it for you:

```text
$CORPUS_DATA/
├── libraries/<name>/              # git repo: PDFs, bib, taxonomy, config
└── corpuscles/<name>_<stamp>/     # output_dir. Never committed
```

The timestamp is deliberate rather than automatic: it means a rebuild never
clobbers a corpuscle something is already serving. Bump it when you want a fresh
build — `corpus run` resumes incrementally, so a new directory every run turns
an update into a full rebuild.

If a variable in a path is unset, `corpus check` fails naming it rather than
creating a directory called `$CORPUS_DATA`.

A typical build directory is:

```text
<output_dir>/
├── documents/<HASH>/         # per-paper artifacts (text, chunks, figures, taxa, anatomy, …)
├── vector_db/lancedb/        # embeddings index
├── taxonomy.sqlite           # Darwin Core snapshot, built by `pipeline.taxonomy_ingest`
├── biblio_authority.sqlite   # deduplicated works + citation graph
├── taxon_mentions.sqlite     # cross-paper taxon index
└── corpus_bundle/                   # distilled served bundle (#60); contains
                              # bundle_manifest.json + a whitelisted subset
                              # of the above. Pass to `corpus serve --output-dir`
                              # for ship-to-host workflows. Skip with
                              # `corpus run --no-bundle`.
```

Three cross-paper layers are rebuildable independently of the per-paper artifacts (no re-running OCR or extraction):

| Layer | File | Built by |
| --- | --- | --- |
| **Taxonomy** — Darwin Core snapshot with synonymy | `taxonomy.sqlite` | `pipeline.taxonomy_ingest` (sources: `dwc` / `dwca` / `worms`) |
| **Bibliography** — deduplicated works + citation graph | `biblio_authority.sqlite` | `bib.authority` + `bib.reconcile` |
| **Taxon mentions** — cross-paper taxon-to-paper index | `taxon_mentions.sqlite` | `pipeline.taxon_mentions` |

Top-level `corpus` commands resolve `config.yaml` from the project root and the
build directory from its `output_dir`. Module-level debugging commands may take
the build directory explicitly. Run two corpora side-by-side by giving each a
separate project root and build directory; they do not share state.

## Installation

### Supported platforms

Check whether your platform is supported before installing.

| Target | Status |
| --- | --- |
| **linux-x86_64** | Supported. |
| **macOS arm64** (Apple Silicon) | Supported. Two extra constraints — see [macOS (Apple Silicon)](#macos-apple-silicon) below. |
| macOS x86_64 (Intel Mac, or Rosetta on Apple Silicon) | Not supported. |
| linux-aarch64 (Graviton, Ampere) | Not yet supported, may be in the future. |

[INSTALL.md](INSTALL.md#supported-platforms) covers optional OCR helpers, the pip-only fallback, and per-platform notes.

### Prerequisites

- **Docker** — needed at pipeline build time for Grobid (PDF metadata + reference parsing). Install from <https://docs.docker.com/engine/install/> (`apt install docker.io` on Debian/Ubuntu; `brew install --cask docker` on macOS). On Linux, add yourself to the `docker` group afterwards or every `docker compose` call below fails with `permission denied ... /var/run/docker.sock`:

  ```bash
  sudo usermod -aG docker $USER    # then log out and back in, or: newgrp docker
  docker run --rm hello-world      # confirms the daemon is reachable as you
  ```

  On HPC without Docker, [Apptainer](https://apptainer.org/) substitutes — see [INSTALL.md](INSTALL.md#grobid-image-choice-and-hosts-without-docker).
- **conda** — a conda installer such as [Miniconda](https://docs.conda.io/projects/miniconda/en/latest/). Any standard distribution works (Anaconda, Miniconda, [Miniforge](https://github.com/conda-forge/miniforge)). **macOS Apple Silicon: see [macOS (Apple Silicon)](#macos-apple-silicon) — the env requires an arm64-native conda.**

### macOS (Apple Silicon)

Two extra constraints apply on Apple Silicon. Both stem from the macOS Intel-arch matrix being unsupported (see [Supported platforms](#supported-platforms) above).

#### 1. conda must be arm64-native

The corpus env's Python must run natively as `arm64`. An x86_64 conda on Apple Silicon runs under Rosetta and traps the install in the unsupported macOS Intel matrix above — `transformers` then silently disables PyTorch and `docling` model loads abort.

Anaconda, Miniconda, and Miniforge all ship arm64 builds, and their downloads pages typically pick the right one for an Apple Silicon visitor. The hazard is an older conda install that predates Apple Silicon support, picking the wrong installer from a multi-button downloads page, or running conda from inside a Rosetta'd terminal.

**Check the conda you have:**

```bash
conda info | grep platform
# must print: platform : osx-arm64
```

If it prints `osx-arm64`, you're set on this constraint (item 2 below still applies). If it prints `osx-64`, install one of the arm64 distributions above alongside the existing conda and use its explicit binary path so the env lands under the right distribution:

```bash
~/miniforge3/bin/conda env create -f environment.yaml
```

The existing conda is left untouched. As an alternative to a second distribution, `CONDA_SUBDIR=osx-arm64 conda env create -f environment.yaml` followed by `conda activate corpus && conda config --env --set subdir osx-arm64` forces the existing x86_64 conda to pull arm64 packages — less battle-tested; details in [INSTALL.md](INSTALL.md#apple-silicon-arm64-native-conda-required).

After install, `corpus check` hard-fails on a Rosetta'd Python, so a wrong-arch env is caught immediately rather than at the first long pipeline run.

#### 2. Grobid runs under x86_64 emulation

The default Grobid image (`lfoppiano/grobid:0.8.1`, the lightweight CRF-only build) is `linux/amd64`; Docker Desktop emulates it on Apple Silicon. In **Settings → General**, enable **"Use Rosetta for x86_64/amd64 emulation"** for the fast path — QEMU still works but is noticeably slower. This image is ~1 GB, boots in seconds, and emits full TEI with in-text reference markers, so it runs fine under emulation with the default `JAVA_OPTS=-Xmx4g` heap. Grobid is only used at pipeline build time, not at MCP serve time, so this overhead is bounded to `corpus run`.

> **Do not use the full DeLFT image (`grobid/grobid:0.8.1`) on Apple Silicon.** Its TensorFlow/DeLFT reference parser requires AVX CPU instructions, which Rosetta 2 does not implement, so the container crash-loops (exit 134 / SIGABRT) no matter how the Rosetta toggle is set — and only after a ~20 GB download. The DeLFT image is an opt-in for **AVX-capable Linux x86_64 hosts** where it improves reference-parsing quality; see the comments in [`docker-compose.yml`](docker-compose.yml).

### Clone and install

```bash
git clone https://github.com/caseywdunn/corpus.git
cd corpus
conda env create -f environment.yaml
conda activate corpus
pip install -e .
bash tools/install_tessdata.sh   # Tesseract OCR language packs
bash tools/install_ocr_extras.sh # pngquant — much smaller OCR'd PDFs
brew install pngquant            # macOS arm64 only — see below
corpus prefetch                  # ~4.8 GB of models, up front
```

`pip install -e .` puts the `corpus` binary on PATH (via `[project.scripts]` in `pyproject.toml`); the package version stays in sync with `pipeline/version.py` so `pip show corpus`, `corpus --version`, and the bundle manifest never drift. `tools/install_tessdata.sh` is required because the conda-forge `tesseract` package ships only low-accuracy `tessdata_fast` language data — see [Language support](#language-support) below. `tools/install_ocr_extras.sh` installs `pngquant`, without which ocrmypdf drops from `--optimize 2` to `--optimize 1`: on a 45-page Russian scan that is the difference between a 35 MB and a 90 MB `processed.pdf`. It matters more since v1.0, which re-OCRs every scanned paper rather than trusting its text layer — budget for it before a large run. **On macOS arm64 the script cannot install it** — conda-forge has no osx-arm64 `pngquant` build, so the script prints the Homebrew command and exits without it. Run `brew install pngquant` yourself, as the install block above does; the script is idempotent, so re-running it afterwards just confirms what you have. Every other platform gets `pngquant` from the script directly. [INSTALL.md](INSTALL.md#higher-ocr-compression-pngquant--jbig2enc) covers the optional `jbig2enc` and the no-root HPC case.

`corpus prefetch` is optional but recommended: it downloads the four models the pipeline otherwise fetches on first use (docling's layout model, TableFormer and `HybridChunker` tokenizer, plus the ~4.3 GB BGE-M3 embedding model), retrying with backoff because HuggingFace throttles anonymous traffic. Getting them now means the first `corpus run` can't stall mid-stage on a slow network. It does not make the run *offline* — HuggingFace is still contacted for revision checks on every run unless you `export HF_HUB_OFFLINE=1`, which is the setting that actually pins a run to the cached snapshot ([INSTALL.md](INSTALL.md#offline-hosts)). Set `HF_HOME` first if your home directory is small or isn't shared across machines, and see [INSTALL.md](INSTALL.md#model-downloads-and-where-they-land) for the offline/HPC pattern — prefetch where there's internet, run with `HF_HUB_OFFLINE=1` where there isn't. `corpus check` reports what's already cached without touching the network.

## Language support

OCR is the only stage where language matters. Each scanned PDF gets its language detected automatically (`langdetect` on the first few pages of extracted text), and the result is routed to a matching [Tesseract](https://github.com/tesseract-ocr/tesseract) language pack — a `<code>.traineddata` file that teaches Tesseract to recognize a particular language or script. Only genuinely born-digital PDFs skip OCR, so packs only matter for scans — but "born-digital" is decided by page geometry, not by whether a text layer is present. A scan that arrives with someone else's OCR baked in still counts as a scan and is re-OCR'd, because third-party layer quality varies wildly and a bad one is invisible downstream.

**What ships by default.** The default fallback set in `config.yaml` (`ocr.ocr_languages_default`: `eng`, `deu`, `fra`, `rus`, `lat`, `spa`, `por`, `chi_sim`, `chi_tra`, `jpn`, `ell`, `kor`) plus `grc` (Ancient Greek, opt-in) and `deu_latf` (19th-c. German Fraktur) are installed by running [`tools/install_tessdata.sh`](tools/install_tessdata.sh) after `conda env create` — it drops the matching `<code>.traineddata` files into `$CONDA_PREFIX/share/tessdata/` directly from the official [`tesseract-ocr/tessdata_best`](https://github.com/tesseract-ocr/tessdata_best) repo.

Running the script is **not optional**, even though `conda activate corpus && tesseract --list-langs` shows ~130 languages already. The conda-forge `tesseract` package bundles [`tessdata_fast`](https://github.com/tesseract-ocr/tessdata_fast) builds — the smallest and least accurate of the three upstream variants (Russian is 3.9 MB fast vs 15.3 MB best), and accuracy on degraded historical scans is exactly what `tessdata_best` buys. The installer replaces any pack it did not itself fetch and records what it installed in `$CONDA_PREFIX/share/tessdata/.corpus_tessdata_best`, so re-running is cheap and `--force` re-downloads everything.

**Without `deu_latf`,** scanned 19th-c. German papers (Goldfuss 1820, Brandt 1837, Pagenstecher 1869, Dönitz 1871, …) OCR to whitespace. The default install bundles it, so no separate step is needed unless you trimmed the language list.

**How to tell if you need more packs.** After a Stage 1 run, `<output_dir>/documents/<HASH>/scan_detection.json` records the detected language for each scanned PDF. Skim those to see what languages your corpus actually contains. If a language is detected but no matching pack is installed, OCR silently falls back to the union of installed packs (English is always appended last) — extraction still succeeds, but accuracy on that paper drops. Adding more languages than you need is safe but slows OCR, so trim `ocr.ocr_languages_default` for a known-narrow corpus.

**Adding a language outside the default set.** The full ISO-to-Tesseract map covers ~40 languages including CJK, Cyrillic, Greek, Arabic, and Indic scripts — see `_ISO_TO_TESSERACT` in [pipeline/scan.py](pipeline/scan.py). Pass the codes to the installer to grab the matching packs:

```bash
bash tools/install_tessdata.sh ara hin tha
```

To make a new language part of the fallback set tried when detection is uncertain, add its code to `ocr.ocr_languages_default` in `config.yaml`.

**Everything past OCR is language-agnostic.** The [BGE-M3](https://huggingface.co/BAAI/bge-m3) embedding model is multilingual (trained on 100+ languages) and built for cross-lingual retrieval — a question in English finds passages in German, Latin, French, and so on. Grobid metadata extraction works across European languages, and the vision LLM that tags figures reads labels in whatever script is on the plate. So once OCR succeeds, no further language configuration is needed.

## Start Grobid before `corpus run`

Grobid runs as a separate service that must be up *before* `corpus run` calls it. `docker compose up -d` runs it in the background; leave it up while you work and stop it with `docker compose stop grobid` when you're done. `corpus run` doesn't auto-launch it (cross-platform auto-launch is awkward — docker on a laptop, Singularity on a cluster, neither on a stripped-down host); `corpus check` confirms reachability before you commit to a long pipeline run.

`docker compose up -d` returns as soon as the container is created, but Grobid needs
another ~30–60 s to load its models and bind the port. Wait for the compose
healthcheck rather than probing immediately — a `Connection refused` in that window
means "still starting", not "broken".

```bash
docker compose up -d grobid              # start in background; persists across runs
docker compose ps grobid                 # wait for (healthy), not just Up
curl -fsS http://localhost:8070/api/isalive   # should print "true"
corpus check                             # confirms grobid + GPU + config + disk
```

## Try it on the demo corpus

The repo ships [demo/](demo/) — a regular corpus project: 4 siphonophore PDFs (born-digital English, born-digital English, a 19th-c. German paper — Schneider 1891, a scan carrying a third-party text layer — and scanned Russian), `siphonophores.bib`, `lexicon.yaml`, `instructions.md`, a pre-built Siphonophorae taxonomy as `taxonomy.zip`, and a `config.yaml` already pointing at all of it. A 5th paper sits in [`tests/fixtures/round2_paper/`](tests/fixtures/round2_paper/) — outside the demo's `input_pdfs` scope — held back for the "add a paper and re-run" implicit-resume scenario exercised by [dev_docs/clean_install_walkthrough.sh](dev_docs/clean_install_walkthrough.sh). The bundled DwC-A means the first `corpus run` doesn't walk the WoRMS REST API — it ingests the full taxonomy from a local file in seconds. One command runs the full pipeline + cross-paper builds + bundle:

```bash
cd demo && corpus run
```

Output lands in `demo/output/` (gitignored). Re-run anytime — `corpus run` is always idempotent.

**What the default demo does and does not exercise.** The demo config sets `figures.panel_detection: ocr` (the CPU-only floor), so a default `corpus run` on `demo/` does **not** run the vision figure pass (Pass 3b). It *does* exercise OCR on three of the four papers: the scanned Russian one, and — since v1.0 re-OCRs anything whose pages are raster images rather than trusting the text layer on them — Schneider 1891 and Pugh 2001 too. Schneider's bundled text layer is itself mediocre third-party OCR (`Prof. J. Victor (Jarus` for *Carus*, `Verlag von "rilhclm Engelmann` for *Wilhelm*), which corpus's own OCR corrects. No paper in the demo exercises the Fraktur (`deu_latf`) path — Schneider is set in roman type. To exercise the vision pass, set `figures.panel_detection: vision-claude` (needs `ANTHROPIC_API_KEY` exported or in `.env`) or `vision-local` (needs a GPU), or pass `corpus run --figure-panels vision-claude`.

## First time run

```bash
mkdir my-corpus && cd my-corpus
corpus init                # scaffold config.yaml from the bundled template
$EDITOR config.yaml        # set input_pdfs, taxonomy, optional bib + lexicon
corpus check               # pre-flight: config, Grobid, GPU, disk, OCR
                           #   toolchain, tessdata packs, model cache
corpus run                 # full pipeline + post-pipeline + bundle, hands-off
corpus status --report     # stage pass-rates + cross-paper artifact ✓/✗
corpus serve               # local MCP server against the freshly built bundle
```

The work divides into two stages, best run on different hardware: Stage 1 is CPU-heavy and embarrassingly parallel; Stage 2 wants a GPU. Each unique PDF is identified by the first 12 hex chars of its SHA-256, and all artifacts live under `<output_dir>/documents/<HASH>/`. `corpus run` is always idempotent — re-runs only do work whose inputs have changed (per-stage state + content fingerprints from v0.2). `--force-rebuild` covers the rare clean-rebuild case.

For large corpora on a SLURM cluster, the whole chain (Stage 1 + embed + finalize) is one line:

```bash
NUM_BATCHES=8 bash slurm/batch_pipeline.sh
```

For long laptop runs that outlast a single SSH session, detach with either tool:

```bash
nohup corpus run > run.log 2>&1 &     # background; tail run.log to follow
# or
tmux new-session -s corpus 'corpus run; bash'   # detach with C-b d
```

## Figure panel detection

Figure ROIs are detected by `figures.panel_detection` in `config.yaml` (#102). The default `ocr` is a cheap, CPU-only pass (Pass 3a) that self-gates to figures whose caption implies multiple lettered panels or separately numbered figures on one shared plate — no GPU or API key needed. Set `figures.panel_detection: vision-local` (needs CUDA/MPS) or `vision-claude` (needs `ANTHROPIC_API_KEY`) to run the more reliable vision pass (Pass 3b) instead, or `off` to skip ROIs entirely. Numeric plate targets remain distinct from A/B/C panels and are restricted to the exact numbers supplied by caption evidence. If a vision backend isn't usable on the host, the run downgrades to the OCR floor with a one-line nudge — Pass 3b never hard-fails deep into the run because of a missing GPU or key. `corpus run --no-vision` likewise downgrades a configured vision backend to the OCR floor.

(Migrating from v0.5? The `vision:` block became `figures:`; `vision.backend` → `figures.panel_detection`, with `none → off` (or `ocr` for the new floor), `local → vision-local`, `claude → vision-claude`. `corpus run` fails loudly with this mapping if it sees a legacy `vision:` block.)

On a SLURM cluster, `slurm/batch_pipeline.sh` chains Pass 3b onto a GPU partition automatically.

## Adding and updating documents

Drop new PDFs into the configured `input_pdfs:` directory and re-run `corpus run`. Implicit resume only re-processes what changed; orphan PDFs (removed from the input set) get their `documents/<HASH>/` and matching LanceDB rows pruned by default, with a 25%-safety-rail (override with `--force-prune`; opt out entirely with `--no-prune`).

Lexicon / taxonomy edits need no extra flag — fingerprints land in `<hash>/<category>.json` and the affected category re-annotates on the next run.

Embedding resume verifies current chunk text, indexed metadata and committed
rows; changed documents replace their previous vectors without duplicating
them. Builds made before the verified-marker format need a one-time
re-embedding. Edits to the configured input BibTeX now refresh metadata only for
papers whose resolved entries changed; adding/removing an entry or renaming a
PDF is detected too. Unchanged OCR, extraction and chunking are reused.
Stage 1 now tracks OCR, figure raster/panel, Grobid consolidation, fallback
chunking and quality-check settings in their consuming stages. Older builds
without configuration receipts need a one-time Stage 1 refresh; preview it with
`corpus run --dry-run`. `corpus status` reports configuration differences when
using the corpuscle's config. Broader update validation is still in progress;
see the [update contract](dev_docs/OVERVIEW.md#corpuscle-update-contract) for
supported behavior and remaining gaps. Do not run concurrent updates against
the same build directory.

Grobid outages do not discard verified cached metadata. Papers with incomplete
Grobid extraction retry when the service returns; `corpus status` reports those
outcomes even when curated BibTeX supplied their headers. Deliberately setting
`grobid.disable: true` (or `--no-grobid` on the extraction command) instead
archives active TEI and removes Grobid-derived data on metadata refresh.
Reenabling regenerates it. See the [recovery contract](dev_docs/OVERVIEW.md#grobid-capability-and-recovery)
for service/model provenance and legacy-cache migration.

## Curating bibliographic metadata

To update the library's source of truth, edit the `.bib` selected by `bib:` in
`config.yaml` and rerun `corpus run`. Resume fingerprints the entry resolved for
each paper, not the whole file. Metadata-only changes reuse OCR and extraction
once the build has current configuration receipts (see the migration note above).

Grobid mis-parses some references. Round-trip via BibTeX:

```bash
corpus bib export -o my_corpus.bib   # current biblio_authority → BibTeX
$EDITOR my_corpus.bib                # fix titles, years, authors
corpus bib import my_corpus.bib      # apply edits back
```

`corpus bib import` works *before* the first `corpus run` too — it stages the edits to a sidecar that's applied automatically when biblio_authority.sqlite first gets built.

Each entry carries a stable `corpus_hash` field that bib_import uses to match edits back to the right `works` row, with DOI as a fallback. The `.bib` is the source of truth for user edits — preserve it across pipeline rebuilds and re-run `bib.importer` afterward to re-apply your curation. Hand-edited entries override Grobid-derived metadata in every MCP tool that reads from the authority DB.

`--bib` (the input flag described in [Bibliographic data for pdfs](#bibliographic-data-for-pdfs-optional)) and the round-trip above are independent: the input flag overrides Grobid's per-paper header from a curated BibTeX *before* the authority DB is built; the round-trip edits the authority DB *after*. Use whichever fits where you already maintain the metadata.

## Distilling a served bundle

The pipeline's **build directory** contains everything `pipeline.main`
produces, including `processed.pdf`, raw Docling dumps, extracted figures and
per-paper logs. Optional page-audit HTML can be generated on demand from those
artifacts; normal builds no longer write a second raster copy of every page.
The MCP server does not need most of this material. [`mcpsrv.bundle`](mcpsrv/bundle.py)
distills it into a substantially smaller **served bundle** by copying only
whitelisted files, scrubbing absolute paths from JSON values, and writing a
versioned `bundle_manifest.json` that the MCP `bundle_info` tool surfaces:

```bash
python -m mcpsrv.bundle <output_dir> <serve_bundle_dir> --version v1.0.0
```

You only need this when **shipping a corpus to a different host** — a remote MCP server, a colleague's machine, an S3 bucket. For local serving against your own pipeline output (the [Deploying MCP server locally](#deploying-mcp-server-locally) section below), point the server straight at `<output_dir>` and skip distillation entirely.

The full file whitelist and path-scrubbing contract are documented in the [`mcpsrv.bundle`](mcpsrv/bundle.py) module docstring.

## Deploying MCP server locally

```bash
corpus serve   # reads bundle path from config.yaml's output_dir
```

Point your MCP client at this. A project-scoped [.mcp.json](.mcp.json) ships in this repo for Claude Code, pointed at `demo/output` so it works after a `cd demo && corpus run` (it needs the `corpus` binary on PATH — activate the conda env first, or edit the `command` to the env's absolute path). Repoint `--output-dir` at your own bundle for real use. For Claude Desktop, edit `~/Library/Application Support/Claude/claude_desktop_config.json`:

```json
{
  "mcpServers": {
    "corpus": {
      "command": "/opt/anaconda3/envs/corpus/bin/corpus",
      "args": ["serve", "--output-dir", "/path/to/output"]
    }
  }
}
```

Restart the client and the corpus tools appear. From there, the [example queries](#example-uses) above become chat messages.

## Deploying MCP server remotely

For sharing a corpus with colleagues or hosting on AWS — bearer-token SSE startup, smoke-test, three-way client-config matrix (Claude Code, Custom Connectors UI, mcp-remote bridge), full EC2 + ALB + S3 runbook — see [DEPLOY.md](DEPLOY.md). One-liner version: `corpus serve --output-dir <bundle> -- --transport sse --host 127.0.0.1 --port 8080 --auth-token-file <token-file>`.

## Using the MCP server

Once your client is configured, open it and confirm the corpus server is connected. Open a [Claude Code](https://claude.com/claude-code) session at the terminal and run `/mcp` — the corpus server should appear in the list along with its tool surface.

**Interactive chat** is the most direct mode. Ask questions like the [example queries](#example-uses) above and get answers streamed back, citing the source papers. Figures *do* come along: `get_figure_image` returns a standards-compliant MCP `ImageContent` block, so image-capable clients (e.g. Claude Desktop) render plates, photographs, and morphological line drawings inline in the chat. The report workflow below is for compiled, multi-figure, or citable outputs — not a workaround for a rendering limitation.

**Reports** are how you reach the rest. Ask the LLM to write a report and it produces a markdown or LaTeX file alongside the chat, which can then be rendered to PDF (Claude Code can call `pandoc` directly; the env bundles the self-contained `tectonic` LaTeX engine, so `pandoc report.md -o report.pdf --pdf-engine=tectonic` works out of the box — Markdown/HTML output needs no TeX at all). Reports can be plain text or pull figures from the corpus by reference, so a morphological-diversity summary with one plate per species is a single prompt away. Other natural fits:

- **Character matrices** compiled from the literature (e.g. "nectophore presence/absence and gastrozooid count for every physonect in the corpus").
- **Compiled data exports** in CSV, TSV, JSONL, or BibTeX so downstream tools can pick up where chat leaves off.

## Additional documentation and resources

- [AGENTS.md](AGENTS.md) — orientation for AI coding agents working in the repo
- [CONTRIBUTING.md](CONTRIBUTING.md) — branching model, release ritual, version bumps
- [CHANGELOG.md](CHANGELOG.md) — what changed in each release
- [dev_docs/OVERVIEW.md](dev_docs/OVERVIEW.md) — pipeline architecture, stage internals, figure pipeline, key files
- [dev_docs/BOUCHET.md](dev_docs/BOUCHET.md) — HPC operational runbook (SLURM, Grobid, job arrays)
- [DEPLOY.md](DEPLOY.md) — AWS deploy runbook (S3 bundle + EC2 systemd)
- [dev_docs/TESTING.md](dev_docs/TESTING.md) — quality test suite, ground truth format, evaluation workflow
- [INSTALL.md](INSTALL.md) — optional OCR extras, pip-only fallback, platform notes
- [dev_docs/MCP_TOOLS.md](dev_docs/MCP_TOOLS.md) — full MCP tool surface
- [dev_docs/API_STABILITY.md](dev_docs/API_STABILITY.md) — what 1.0 freezes, what counts as a breaking change, and the deprecation path
- [dev_docs/PLAN.md](dev_docs/PLAN.md) — roadmap and design decisions
- [dev_docs/clean_install_walkthrough.sh](dev_docs/clean_install_walkthrough.sh) — copy-paste UX walkthrough: fresh env → build → serve, exercising every operator-facing verb at least once
- [dev_docs/PLATFORM_SMOKE.md](dev_docs/PLATFORM_SMOKE.md) — manual fallback / release-time verification (CI tiers T0–T3 in [`.github/workflows/`](.github/workflows/) are the authoritative coverage); references [dev_docs/ec2_smoke.sh](dev_docs/ec2_smoke.sh) for the T3-bare clean-room Linux validation

External:

- [MCP (Model Context Protocol)](https://modelcontextprotocol.io/) — the standard the query interface speaks
- [Docling tutorial](https://youtu.be/9lBTS5dM27c?si=d8cS4wbY6eGXaHH1), based on [this repo](https://github.com/daveebbelaar/ai-cookbook/tree/main/knowledge/docling)
- [Docling figure export docs](https://docling-project.github.io/docling/examples/export_figures/)
- [docling-parse](https://github.com/docling-project/docling-parse)
