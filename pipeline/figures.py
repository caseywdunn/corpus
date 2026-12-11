"""Figure + caption joint-object utilities and the figures_report.html
generator.

Figure+caption as a first-class object; see dev_docs/OVERVIEW.md "Figure
pipeline". Three concerns live here:

1. :func:`extract_caption_info` — pull caption text, page, and bbox for a
   docling Picture, first via docling's own caption linker, then via a
   proximity-based heuristic fallback over the document's TextItems, so
   figures without an explicit docling caption link still get one.
2. :func:`parse_figure_number` — best-effort extraction of the numeric
   identifier from a caption string ("Figure 3. ..." → "3"). Handles the
   common English / German / French / Russian forms.
3. :func:`link_chunks_to_figures` — post-chunking cross-reference pass
   that scans chunk text for "Fig. N" mentions and records bidirectional
   links (``chunk["figure_refs"]``, ``figure["referenced_in_chunks"]``).

Plus a small HTML report generator that a human can open to QC the whole
set of figures+captions for one paper at a glance.
"""

from __future__ import annotations

import html
import io
import json
import logging
import os
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

logger = logging.getLogger(__name__)


_PLATE_CAPTION_RE = re.compile(
    r"^\s*(?:plate|pl\.?|tafel|planche)\s*"
    r"(?:\d+|[IVXLCDM]+(?![A-Za-z]))",
    re.IGNORECASE,
)


# Multilingual "figure" prefix. Plate/Abbildung/Рисунок etc. all map to the
# same reference namespace — figure_refs_in_chunks just tracks the number.
# Covers English, German, French, Russian, Spanish, Italian variants, plus
# archaic German "Tafel" (Taf.) and Latin "Tabula" (Tab.) used as plate
# labels in 19th-c. monographs (#16).
_FIGURE_PREFIX = (
    r"fig(?:ures?|s\.?|\.?)|abb(?:ildung|\.?)|pl(?:ate|\.?)|plate|рис(?:унок|\.?)"
    r"|image|illustration|lám(?:ina|\.?)|tav(?:ola|\.?)|bild"
    r"|text[\-\s]?fig(?:ure|\.?)"
    r"|taf(?:el|\.?)|tab(?:ula|\.?)"
)

_FIGURE_REF_RE = re.compile(
    r"""
    \b
    (?:"""
    + _FIGURE_PREFIX
    + r""")   # prefix
    \s*
    ([A-Za-z]\d+\b|\d+(?:\s*[-\u2013\u2014]\s*\d+)?) # number or compound/range
    """,
    re.IGNORECASE | re.VERBOSE,
)

# The opener a *caption* may begin with. Deliberately more tolerant than
# `_FIGURE_PREFIX`, and deliberately not shared with it: `_FIGURE_REF_RE` scans
# running body text, where a loose prefix would bind prose to figure numbers.
# This one is anchored to the start of a caption and must be followed by a
# number, which is a far tighter context.
#
# The tolerance is for OCR damage, and it is the single largest cause of
# missing figure numbers (#205). "FIG." set in small caps is misread
# document-wide, and damaged spellings such as ``Fic``, ``Fi``, ``Figg`` and
# ``Frc`` are common in historical scans. So `F` plus up to four letters, then
# a number. `Figur` is not damage at all —
# it is the German spelling, which `fig(?:ure|\.?)` could not reach either.
# `Puc` is `Рис` read as Latin lookalikes (Р→P, и→u, с→c).
# Openers spelled correctly. These may be followed by an Arabic or a Roman
# number with no separator — "PLATE XXI", "Plate IV.", "Figur 23".
_CAPTION_OPENER_EXACT = (
    r"fig(?:ure|ur|s)?|figg|abb(?:ildung)?|pl(?:ate)?(?=[\s.])|рис(?:унок)?"
    r"|taf(?:el)?|tab(?:ula)?|lám(?:ina)?|tav(?:ola)?|bild|image|illustration"
    r"|text[\-\s]?fig(?:ure)?"
)

# Openers mangled by OCR. "FIG." set in small caps comes back as "Fic.",
# "Frc.", "Fi.", "Fi1G.", "Fi16." — and on this corpus the damaged spellings
# outnumber the correct one. Digits are allowed inside because OCR inserts
# them there; "Puc" is "Рис" read as Latin lookalikes.
#
# This branch REQUIRES following label punctuation (period or comma), and the
# exact branch above does not. Without that, the pattern is far too eager:
# "from  the  coasts of British Columbia" matched opener "fro" and then read
# the "m" of "from" as Roman numeral M, giving a handwritten marginal
# scribble the figure number 1000. The measured damaged spellings carry a
# period or OCR-substituted comma, so requiring that punctuation closes the
# hole without losing those labels.
_CAPTION_OPENER_FUZZY = r"f[a-z0-9]{1,5}|p[a-z]?[uy]c"

# A very small number of figure labels survive OCR while the digits do not:
# Totton's ``Fig. 10`` and ``Fig. 101`` recur as ``Fic. ro`` and ``Fic. ror``.
# Keep these spellings narrow and require the caption-label context below;
# accepting arbitrary OCR-like letter runs would turn prose into identifiers.
_OCR_FIGURE_NUMBER_TOKEN = r"r[o0](?:r)?(?![A-Za-z])"
_FIGURE_NUMBER_TOKEN = (
    r"(?:[a-z]\d+\b|\d+(?:\.\d+)?[a-z]?|[IVXLCDMivxlcdm]+(?![A-Za-z])|"
    + _OCR_FIGURE_NUMBER_TOKEN + r")"
)

_FIGURE_NUMBER_IN_CAPTION_RE = re.compile(
    r"^[\s._\-\u2013\u2014\u00b7\u2022]*(?:"
    r"(?:" + _CAPTION_OPENER_EXACT + r")\s*\.?\s*"
    r"|(?:" + _CAPTION_OPENER_FUZZY + r")\s*[.,]\s*"  # punctuation required
    r")"
    r"(" + _FIGURE_NUMBER_TOKEN + r")",
    re.IGNORECASE,
)

# A singular, fully spelled chapter label is one source identifier, not an
# enumerated range. Abbreviated/plural openers retain ordinary range behavior
# (e.g. "Figs. 58-63"). See #343 for the source-checked sponge book.
_CHAPTER_FIGURE_CAPTION_RE = re.compile(
    r"^[\s._\-\u2013\u2014\u00b7\u2022]*Figure\s*\.?\s*"
    r"(\d+)\s*[-\u2013\u2014]\s*(\d+)(?=\s|[.])", re.IGNORECASE,
)

# Numbered entries inside a caption block. Unlike
# ``_FIGURE_NUMBER_IN_CAPTION_RE`` this is deliberately unanchored: one text
# item can contain ``Fig. 10 ... Fig. 11 ... Fig. 12 ...``. Numeric connectors
# belong here; lettered panels are parsed independently by
# ``parse_panels_from_caption`` and cannot become figure numbers.
_FIGURE_ENUM_TOKEN = _FIGURE_NUMBER_TOKEN
_FIGURE_ENUM_CONNECTOR = (
    r"(?:,\s*(?:&|und|and|et|u\.?)?|&|und|and|et|u\.?|[-\u2013\u2014])"
)
_CAPTION_FIGURE_ENTRY_RE = re.compile(
    r"(?<![A-Za-z])(?:"
    r"(?:" + _CAPTION_OPENER_EXACT + r")\s*\.?\s*"
    r"|(?:" + _CAPTION_OPENER_FUZZY + r")\s*[.,]\s*"
    r")"
    r"(?P<first>" + _FIGURE_ENUM_TOKEN + r")"
    r"(?P<tail>(?:\s*" + _FIGURE_ENUM_CONNECTOR + r"\s*"
    + _FIGURE_ENUM_TOKEN + r")*)",
    re.IGNORECASE,
)
_FIGURE_ENUM_TAIL_TERM_RE = re.compile(
    r"(?P<connector>" + _FIGURE_ENUM_CONNECTOR + r")\s*"
    r"(?P<number>" + _FIGURE_ENUM_TOKEN + r")",
    re.IGNORECASE,
)


# Roman numerals up to MMMM (4000) — covers any plate number we'll
# realistically encounter. Used by parse_figure_number to convert
# archaic Roman labels to a canonical Arabic form so body-text
# references "Fig. 4" can join to plate captions written "Plate IV." (#16).
_ROMAN_RE = re.compile(
    r"^m{0,4}(cm|cd|d?c{0,3})(xc|xl|l?x{0,3})(ix|iv|v?i{0,3})$",
    re.IGNORECASE,
)
_ROMAN_VALUES = {"i": 1, "v": 5, "x": 10, "l": 50, "c": 100, "d": 500, "m": 1000}


def _roman_to_int(token: str) -> Optional[int]:
    """Convert a Roman numeral to int. Returns None for non-Romans (incl. plain digits)."""
    s = token.strip().lower()
    if not s or not _ROMAN_RE.match(s):
        return None
    total = 0
    prev = 0
    for c in reversed(s):
        v = _ROMAN_VALUES.get(c, 0)
        if v == 0:
            return None
        if v < prev:
            total -= v
        else:
            total += v
        prev = v
    return total or None


# ---------------------------------------------------------------------------
# Caption → panel parsing (Pass 2.5; dev_docs/OVERVIEW.md "Figure pipeline")
# ---------------------------------------------------------------------------

# Strips the leading "Fig. N" / "Figure N" / "Plate N" etc. from a caption
# so the remaining body is where we look for panel labels. Multilingual to
# match the corpus coverage (English, German, French, Russian).
_CAPTION_BODY_PREFIX_RE = re.compile(
    r"^\s*(?:fig(?:ure|\.?)|abb(?:ildung|\.?)|pl(?:ate|\.?)|plate|рис(?:унок|\.?))"
    r"\s*\d+(?:[\-\u2013\u2014]\d+)?[.:]?\s*",
    re.IGNORECASE,
)

# A letter followed by period, with word-boundary guards: not preceded by
# another letter (so "Dr." / "Mr." / "pH" don't match), the period must be
# followed by whitespace or end-of-string.
_PANEL_PERIOD_RE = re.compile(r"(?<![A-Za-z.])([A-Z])\.(?=\s|$)")

# A person's initial looks exactly like a period-style panel label. In a
# taxonomic corpus both are everywhere: "(A. Agassiz)" is a species
# authority, "Photo credit to C. Munro" is a credit line, and the naive
# pattern turned both into panels — 17 bogus records in a 32-paper
# corpus, including {'label': 'C', 'description': 'Munro'}. These are the
# contexts where an initial is unambiguous.
_INITIAL_SURNAME_RE = re.compile(r"^\s+[A-Z][a-zÀ-ÿ]+")
_CREDIT_CONTEXT_RE = re.compile(
    r"(credit|courtesy|photo(graph)?s?\s+by|drawn\s+by|after|from|©|copyright)"
    r"[^.]{0,16}$",
    re.IGNORECASE,
)
_AUTHORITY_TAIL_RE = re.compile(r"^\s+[A-Z][a-zÀ-ÿ]+\s*(?:\)|,\s*\d{4})")


def _is_person_initial(body: str, start: int, end: int) -> bool:
    """True when a ``X.`` match is someone's initial, not a panel label.

    Requires a capitalised word to follow — an initial is always part of
    a name — plus one of: a credit phrase just before it, an opening
    parenthesis immediately before it (the ``(A. Agassiz)`` authority
    form), or a closing paren / four-digit year just after the surname.
    A caption that genuinely opens a panel with a capitalised word
    ("A. *Nanomia bijuga* colony, scale bar 1 cm") matches none of
    those and is left alone.
    """
    before = body[:start]
    if re.search(r"(?:\(|&)\s*$", before):
        return True
    after = body[end:]
    if re.match(r"\s*&\s*[A-Z]\.", after):
        return True
    if not _INITIAL_SURNAME_RE.match(after):
        return False
    if _CREDIT_CONTEXT_RE.search(before):
        return True
    if re.search(
        r"(?:photo(?:graph)?s?\s+by|credit\s+to|courtesy\s+of)\s+"
        r"(?:[A-Z]\.\s*[A-Z][a-zÀ-ÿ]+\s+(?:and|&)\s+)+$",
        before, re.IGNORECASE,
    ):
        return True
    if re.search(r"\(\s*$", before):
        return True
    if _AUTHORITY_TAIL_RE.match(after):
        return True
    return False

# Parenthesized panel label — tolerates Siebert-style "( A )" with internal
# whitespace. Must not be adjacent to letters (so "(NaCl)" doesn't match).
_PANEL_PAREN_RE = re.compile(r"(?<![A-Za-z])\(\s*([A-Z])\s*\)(?![A-Za-z])")

# Explicit parenthesized lists, e.g. "upper (A, D), lower (B, E)".
_PANEL_LIST_RE = re.compile(r"\(\s*([A-Z](?:\s*,\s*[A-Z])+)\s*\)")

# Comma-style panel labels are common in monograph captions: ``A, dorsal
# view; B, lateral view`` and ``A, B, female gonophore``.  Requiring an
# uppercase singleton plus a following comma keeps ordinary prose and
# lowercase abbreviation keys out; the contiguous-A sanity check below is
# the second guard.  This is a panel marker, not a numeric figure-list
# connector (#203).
_PANEL_COMMA_RE = re.compile(r"(?<![A-Za-z])([A-Z])\s*,(?=\s)")

# A-C / A–C / A—C ranges. The end letter must come after the start letter
# alphabetically — otherwise it's not a valid range.
_PANEL_RANGE_RE = re.compile(
    r"(?<![A-Za-z])([A-Z])\s*[\-\u2013\u2014]\s*([A-Z])(?=[.,:;\s)]|$)"
)

# Figure captions often end in an abbreviation glossary (``C.ped = pedicular
# canal; H = hydroecium``). OCR can split ``C.rad`` into ``C. rad``, which is
# indistinguishable from a period-style panel unless marker scanning stops at
# the start of that glossary.
_CAPTION_GLOSSARY_RE = re.compile(
    r"(?<![A-Za-z0-9])(?P<key>[A-Z][A-Za-z0-9.]{0,10}|[a-z]{1,4})\s*="
)


def parse_panels_from_caption(caption_text: str) -> List[Dict]:
    """Extract panel labels + descriptions from a figure caption.

    Handles the common panel conventions found in the corpus:

    * ``A. upper and B. lower views …`` — letter + period
    * ``(A) Paired samples (B) and (C) …`` — parenthesized (with optional
      internal whitespace, ``( A )`` also matches)
    * ``A, dorsal view; B, lateral view`` — letter + comma
    * ``A-C. scale 2 mm`` — ranges (expand to A, B, C with shared description)

    Returns a list ``[{label, description, kind}]`` in alphabetical order
    of label, one entry per unique panel. Duplicate labels (common in
    captions that list panels once for description and again for a scale
    spec) keep the first individual description. A range supplies shared
    context, retained in ``shared_descriptions`` when an individual
    description is also present.

    Returns an empty list for captions with no panel markers; callers
    decide what to do with that (non-panelled figures are the common
    case).
    """
    if not caption_text:
        return []
    body = _CAPTION_BODY_PREFIX_RE.sub("", caption_text).strip()
    if not body:
        return []
    glossary_terms = list(_CAPTION_GLOSSARY_RE.finditer(body))
    # Equalities can be part of a panel description (``n = 16; p = .04``).
    # Require both a repeated assignment shape and a compound abbreviation
    # key such as ``C.ped`` before treating the suffix as a glossary.
    glossary_start = (
        glossary_terms[0].start()
        if len(glossary_terms) >= 2
        and any("." in match.group("key") for match in glossary_terms)
        else None
    )

    # Gather markers ordered by start position. Each marker is
    # (start, end, label_or_range, kind).
    markers: List = []
    # Ranges first so we can suppress individual labels inside their span.
    range_spans: List = []
    for m in _PANEL_RANGE_RE.finditer(body):
        s, e = m.group(1), m.group(2)
        if ord(e) <= ord(s):
            continue
        markers.append((m.start(), m.end(), (s, e), "range"))
        range_spans.append((m.start(), m.end()))

    def _in_range_span(pos: int) -> bool:
        return any(s <= pos < e for s, e in range_spans)

    for m in _PANEL_LIST_RE.finditer(body):
        markers.append((m.start(), m.end(), re.findall(r"[A-Z]", m.group(1)), "list"))
        range_spans.append((m.start(), m.end()))

    for m in _PANEL_PAREN_RE.finditer(body):
        if _in_range_span(m.start()):
            continue
        markers.append((m.start(), m.end(), m.group(1), "paren"))

    for m in _PANEL_COMMA_RE.finditer(body):
        if _in_range_span(m.start()):
            continue
        markers.append((m.start(), m.end(), m.group(1), "comma"))

    for m in _PANEL_PERIOD_RE.finditer(body):
        if _in_range_span(m.start()):
            continue
        if glossary_start is not None and m.start() >= glossary_start:
            continue
        if _is_person_initial(body, m.start(), m.end()):
            continue
        # An inline genus abbreviation is not a new dotted panel marker.
        # The measured Sutherland caption has explicit (A)/(B), then
        # "swimming by N. bijuga" and "with N. bijuga". Admitting N (#324)
        # otherwise makes the sparse-label check discard both real panels.
        # Preserve a letter independently declared by a range/list/parenthesis,
        # and ordinary dotted definitions such as "N. upper view".
        declared = any(
            (data[0] <= m.group(1) <= data[1] if kind == "range"
             else m.group(1) in data if kind == "list"
             else m.group(1) == data)
            for _start, _end, data, kind in markers
        )
        if (not declared
                and re.search(r"\b(?:by|with)\s+$", body[:m.start()], re.IGNORECASE)
                and re.match(r"\s+[a-z][a-z]+\b", body[m.end():])):
            continue
        markers.append((m.start(), m.end(), m.group(1), "period"))

    markers = [marker for marker in markers if not re.search(
        r"\b(?:fig(?:ure)?s?\.?|abb\.?)\s*\d+[\s,:(]*$",
        body[:marker[0]], re.IGNORECASE,
    )]
    markers.sort(key=lambda t: t[0])
    if not markers:
        return []

    # Individual descriptions identify a panel more precisely than an opening
    # range. Retain the shared context without letting a later scale repeat
    # replace the first individual description (#324).
    panels: Dict[str, Dict] = {}
    for i, (start, end, data, kind) in enumerate(markers):
        next_start = markers[i + 1][0] if i + 1 < len(markers) else len(body)
        raw_desc = body[end:next_start]
        # Clean up leading punctuation/whitespace and trailing separators.
        desc = raw_desc.strip(" \t\n.,;:)(")
        if kind == "period" and not desc:
            continue
        if kind == "list":
            # In "upper (A, D), lower (B, E)", each list qualifies the
            # preceding phrase. Do not assign the following view to it.
            previous_end = markers[i - 1][1] if i else 0
            preceding = body[previous_end:start].strip(" \t\n.,;:)(")
            desc = preceding or desc
        if kind in {"range", "list"}:
            labels = (list(map(chr, range(ord(data[0]), ord(data[1]) + 1)))
                      if kind == "range" else data)
            for lbl in labels:
                entry = panels.setdefault(
                    lbl, {"label": lbl, "description": desc, "kind": kind},
                )
                shared = entry.setdefault("shared_descriptions", [])
                if desc and desc not in shared:
                    shared.append(desc)
        else:
            lbl = data
            entry = panels.setdefault(
                lbl, {"label": lbl, "description": desc, "kind": kind},
            )
            if desc and (entry["kind"] in {"range", "list"} or not entry["description"]):
                entry.update(description=desc, kind=kind)

    # Sanity filter: real panel sets are a contiguous run starting at 'A'
    # ({A}, {A,B}, {A,B,C}, …). A sparse set of fewer than four labels with a
    # gap or outlier (B/L, A/L) is almost
    # always a false positive — the matcher latching onto Latin binomial
    # abbreviations (``L. patritii``, ``E. richardi``) or section
    # letters ("Section B: …"). A long explicit set may contain real gaps —
    # Totton Figure 74 is A--H, K, L — so four or more markers are sufficient
    # to retain the printed set, including later letters through Z (#324).
    if panels:
        letters = sorted(panels)
        if letters[0] != "A":
            return []
        # Require contiguous a..n sequence
        expected = [chr(ord("A") + i) for i in range(len(letters))]
        if letters != expected and len(letters) < 4:
            return []

    return [panels[k] for k in sorted(panels)]


# Broad "Fig. N" / "Figure N" / "Рис. N" mention matcher — used to detect
# figures the running text cites that docling didn't extract. Trailing
# lookahead excludes "Fig. 4.1" (subsection) and "Figure N,000" (numerics).
_FIGURE_MENTION_RE = re.compile(
    r"\b(?:" + _FIGURE_PREFIX + r")\s*([A-Za-z]\d+\b|\d+(?:\s*[-\u2013\u2014]\s*\d+)?)(?![\w.,]\d)",
    re.IGNORECASE,
)

_PLURAL_FIGURE_REF_RE = re.compile(r"^fig(?:ures|s)\.?(?=\s)", re.IGNORECASE)


def _extract_caption_candidate_for_number(text: str, figure_number: str) -> str:
    """Best-effort pull of the caption for a given ``Fig. N`` from the
    running text — used when docling misses the figure but the caption
    text is still present in ``text.json``.

    Strategy: find every occurrence of ``Fig. N`` in ``text``; for each
    one take the text from that point until the next ``Fig. <any>``
    mention (or end of text, capped at 600 chars); return the longest
    such span. Cross-refs like "(Fig. 4)" in body text end at the closing
    paren / short period; real caption definitions run much longer, so
    the longest-span rule reliably separates them.
    """
    if not text or not figure_number:
        return ""
    specific = re.compile(
        r"(?:" + _FIGURE_PREFIX + r")\s*" + re.escape(str(figure_number))
        + r"(?![\w.,]\d)",
        re.IGNORECASE,
    )
    mentions = [(m.start(), m.end()) for m in specific.finditer(text)]
    if not mentions:
        return ""
    any_fig = re.compile(
        r"(?:" + _FIGURE_PREFIX + r")\s*(?:[a-z]\d+|\d+)",
        re.IGNORECASE,
    )
    best = ""
    for start, end in mentions:
        # Find the next "Fig. <any>" occurrence after this one ends.
        next_match = next(any_fig.finditer(text, end), None)
        stop = next_match.start() if next_match else len(text)
        stop = min(stop, start + 600)
        candidate = text[start:stop].strip()
        if len(candidate) > len(best):
            best = candidate
    return best[:600]


def detect_missing_figures(text: str, extracted_numbers) -> List[Dict]:
    """Return a list of figures the text mentions but that docling didn't
    extract (no matching ``figure_number`` in figures.json).

    ``extracted_numbers`` may be any iterable of strings or ints — they're
    normalised to strings for the set comparison.

    Two heuristic filters eliminate the common false-positive classes:

    1. **Cross-reference shape** — if every occurrence of ``Fig. N`` in
       the running text is immediately followed by ``)`` (the closing
       paren of a body-text citation like ``(Fig. N)``), the number is
       probably just a cross-ref and not a missing caption.
    2. **Out-of-range** — references to figures from *other* papers
       (Totton 1965's Fig. 70, Lens & van Riemsdijk's Fig. 89) will use
       figure numbers much larger than the paper's own range. We drop
       any number whose integer value is more than twice the largest
       extracted figure number (+10 buffer for short papers).
    """
    if not text:
        return []
    extracted = {str(n) for n in (extracted_numbers or [])}

    # Collect all mentions with their character positions so filters can
    # inspect context.
    mentions_by_num: Dict[str, List[int]] = {}
    chapter_labels = {
        f"{m.group(1)}-{m.group(2)}"
        for line in text.splitlines()
        if (m := _CHAPTER_FIGURE_CAPTION_RE.match(line))
    }
    for m in _FIGURE_MENTION_RE.finditer(text):
        for number in _reference_figure_numbers(
            m.group(1), extracted | chapter_labels,
            plural=bool(_PLURAL_FIGURE_REF_RE.match(m.group(0))),
        ):
            mentions_by_num.setdefault(number, []).append(m.end())

    missing = set(mentions_by_num) - extracted
    if not missing:
        return []

    # Out-of-range filter based on the paper's own figure-number range.
    # Fall back to 'no filter' if the paper extracted nothing, so small /
    # malformed papers don't silently suppress real missings.
    int_extracted = [int(n) for n in extracted if n.isdigit()]
    max_own = max(int_extracted) if int_extracted else 0
    out_of_range_cutoff = max(2 * max_own, max_own + 10) if max_own else None

    out: List[Dict] = []
    for num in sorted(missing, key=lambda n: int(n) if n.isdigit() else 10**9):
        if out_of_range_cutoff is not None and num.isdigit():
            if int(num) > out_of_range_cutoff:
                continue
        ends = mentions_by_num[num]
        # Shape filter: if EVERY occurrence is followed within a few chars
        # by a closing paren, treat as cross-ref only.
        def is_crossref(end_pos: int) -> bool:
            window = text[end_pos : end_pos + 8]
            # Allow a panel-letter suffix like 'A)' between the number and
            # the ')': "Fig. 10A, B)" should still count as cross-ref.
            return bool(re.match(r"[A-Z]?[,\s\-\u2013A-Z]*\)", window))
        if ends and all(is_crossref(p) for p in ends):
            continue

        out.append({
            "figure_number": num,
            "caption_text_candidate": _extract_caption_candidate_for_number(text, num),
            "detection_reason": "mentioned_in_text_but_no_extracted_figure",
            "mention_count": len(ends),
        })
    return out


def parse_figure_number(caption_text: str) -> Optional[str]:
    """Extract the figure number from the start of a caption string.

    Returns ``"3"`` for ``"Figure 3. Nectophore of Nanomia cara ..."``.
    Returns None if the caption doesn't start with a recognizable prefix —
    some captions (e.g., "Plate 2.") still match because we cover plate/
    pl/Abb/Pl/Рис.

    Roman numerals (e.g. "Plate IV.", "Taf. III.") are normalized to
    their Arabic form ("4", "3") so they join cleanly to body-text
    references that use Arabic numerals (#16). Best-effort, intended
    as a join key for body-text references, not as a canonical
    identifier.
    """
    if not caption_text:
        return None
    if chapter := _CHAPTER_FIGURE_CAPTION_RE.match(caption_text):
        return f"{chapter.group(1)}-{chapter.group(2)}"
    m = _FIGURE_NUMBER_IN_CAPTION_RE.match(caption_text)
    if not m:
        return None
    num = m.group(1)
    # Pure Roman numeral → Arabic; Arabic stays as-is. The character
    # class ``[IVXLCDM]`` in the capture overlaps with single letters
    # that are panel labels in body text, but here the alternation in
    # the regex placed the digit branch first so an Arabic match wins.
    return _canonical_figure_number(num)


def _canonical_figure_number(token: str) -> str:
    token = (token or "").strip()
    if re.fullmatch(_OCR_FIGURE_NUMBER_TOKEN, token, re.IGNORECASE):
        return token.lower().replace("r", "1").replace("o", "0")
    if re.fullmatch(r"[A-Za-z]\d+", token):
        return token.upper()
    roman = _roman_to_int(token)
    return str(roman) if roman is not None else token.lower()


_EMBEDDED_DAMAGED_FIGURE_NUMBER_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:fic|frc|fie|fi\d{1,3}|puc)\s*[.,]\s*"
    r"(" + _FIGURE_NUMBER_TOKEN + r")",
    re.IGNORECASE,
)
_EMBEDDED_CAPTION_PREFIX_LIMIT = 64


def parse_structural_caption_number(caption_text: str) -> Optional[str]:
    """Parse a number from a structurally linked caption.

    Docling occasionally links the right caption while OCR moves a short
    species heading in front of its damaged label (for example
    ``Physalia physalis Fic. 6``). That is strong enough evidence to recover
    the number, but only on the structural-link path: a general unanchored
    search would promote the many source citations in caption and body prose.

    Embedded recovery is deliberately limited to measured damaged openers,
    the first 64 characters, and a punctuation-free alphabetic prefix.
    ``parse_figure_number`` remains start-anchored for every other caller.
    """
    direct = parse_figure_number(caption_text)
    if direct:
        return direct
    text = caption_text or ""
    match = _EMBEDDED_DAMAGED_FIGURE_NUMBER_RE.search(
        text[:_EMBEDDED_CAPTION_PREFIX_LIMIT],
    )
    if not match:
        return None
    prefix = text[:match.start()].strip()
    if not prefix or re.search(r"[\d,.;:()\[\]]", prefix):
        return None
    return _canonical_figure_number(match.group(1))


def caption_figure_entries(caption_text: str) -> List[Dict]:
    """Split an enumerating caption into one entry per figure number.

    ``Fig. 10. ... Fig. 11. ...`` yields separate text for 10 and 11.
    Lists (``Figur 8 und 9``) share one text segment, while numeric ranges
    (``Fig. 58-63``) expand inclusively. Lettered panels remain outside this
    parser and are handled by :func:`parse_panels_from_caption`.
    """
    text = caption_text or ""
    if not parse_figure_number(text):
        return []
    raw_matches = list(_CAPTION_FIGURE_ENTRY_RE.finditer(text))
    matches = []
    for match in raw_matches:
        if not matches:
            matches.append(match)
            continue
        # A later opener begins another enumerated entry only at a line or
        # punctuation boundary. This admits ``Fig. 1. ... Fig. 2`` while
        # excluding references inside caption prose (``see Fig. 9`` and
        # ``(Fig. 9)``), which otherwise clone unrelated figures onto plates.
        before = text[:match.start()]
        line_prefix = before[before.rfind("\n") + 1:]
        if not line_prefix.strip():
            matches.append(match)
            continue
        previous = before.rstrip()[-1:]
        # A comma or colon is not a new caption boundary. In particular,
        # historical captions routinely end with source citations such as
        # ``(from Totton, 1954, fig. 36)``; admitting the comma cloned or
        # reassigned the current picture under 36 during plate reconciliation.
        # Enumerated prose entries are sentence/semicolon separated; compact
        # numeric lists are already parsed from the first opener's tail.
        if previous in ".;":
            matches.append(match)
    entries: List[Dict] = []
    seen = set()
    for i, match in enumerate(matches):
        stop = matches[i + 1].start() if i + 1 < len(matches) else len(text)
        segment = text[match.start():stop].strip()
        chapter = _CHAPTER_FIGURE_CAPTION_RE.match(segment)
        if chapter:
            number = f"{chapter.group(1)}-{chapter.group(2)}"
            if number not in seen:
                seen.add(number)
                entries.append({"figure_number": number, "caption_text": segment})
            continue
        numbers = [_canonical_figure_number(match.group("first"))]
        previous = numbers[0]
        for term in _FIGURE_ENUM_TAIL_TERM_RE.finditer(match.group("tail") or ""):
            connector = term.group("connector").lower().rstrip(".")
            number = _canonical_figure_number(term.group("number"))
            if connector in {"-", "\u2013", "\u2014"} \
                    and previous.isdigit() and number.isdigit():
                start, end = int(previous), int(number)
                if 0 < end - start <= 100:
                    numbers.extend(str(n) for n in range(start + 1, end + 1))
                elif number not in numbers:
                    numbers.append(number)
            elif number not in numbers:
                numbers.append(number)
            previous = number
        for number in numbers:
            if number in seen:
                continue
            seen.add(number)
            entries.append({
                "figure_number": number,
                "caption_text": segment,
            })
    return entries


def _reference_figure_numbers(
    token: str, known: set[str], *, plural: bool = False,
) -> List[str]:
    """Prefer a document's chapter namespace; expand an ordinary short range."""
    token = re.sub(r"\s*[-\u2013\u2014]\s*", "-", token)
    if "-" not in token:
        return [token.upper()]
    left, right = token.split("-", 1)
    if not plural and (
        token in known or any(
            number.startswith(f"{left}-") and number.partition("-")[2].isdigit()
            for number in known
        )
    ):
        return [token]
    start, end = int(left), int(right)
    if 0 < end - start <= 100:
        return [str(n) for n in range(start, end + 1)]
    return [left]


def _caption_entry_for_number(text: str, figure_number: Optional[str]) -> str:
    """Return one figure's slice of a grouped caption, when present."""
    if figure_number is None or not parse_figure_number(text):
        return ""
    wanted = str(figure_number).lower()
    for entry in caption_figure_entries(text):
        if entry["figure_number"] == wanted:
            return entry["caption_text"]
    return ""


# The Roman branch is guarded by `(?![A-Za-z])` because `[IVXLCDM]` overlaps
# with ordinary words: without it, "Fig5 caption" reads the "c" of "caption"
# as Roman 100. The digit branch keeps its optional trailing letter, which is
# real sub-numbering ("3a"), so the guard applies to the Roman branch only.


def _prov_to_bbox_and_page(prov_item) -> Tuple[Optional[List[float]], Optional[int]]:
    """Normalize a docling ProvenanceItem to (bbox_list, page_no) or Nones."""
    page_no = getattr(prov_item, "page_no", None)
    bbox = getattr(prov_item, "bbox", None)
    bbox_list: Optional[List[float]] = None
    if bbox is not None:
        try:
            bbox_list = [float(bbox.l), float(bbox.b), float(bbox.r), float(bbox.t)]
        except Exception as e:
            logger.debug("Could not serialize docling bbox: %s", e)
    return bbox_list, page_no


def _item_label(item) -> str:
    """Return a docling item's label without depending on its enum version."""
    label = getattr(item, "label", "")
    return str(getattr(label, "value", label) or "").lower()


def _text_fragments(item) -> Iterable[Tuple[str, List[float], int]]:
    """Yield the text belonging to each provenance span of a docling item.

    Docling can merge text across a page boundary into one TextItem. In that
    case ``item.text`` does not start with the label printed on the second
    page, and looking only at ``prov[0]`` makes that label invisible. The
    provenance ``charspan`` values retain the split, so use them whenever they
    identify a non-empty substring.
    """
    text = getattr(item, "text", "") or ""
    for prov in getattr(item, "prov", None) or []:
        bbox, page = _prov_to_bbox_and_page(prov)
        if bbox is None or page is None:
            continue
        fragment = text
        span = getattr(prov, "charspan", None)
        if span is not None:
            try:
                start, end = int(span[0]), int(span[1])
                if 0 <= start < end <= len(text):
                    fragment = text[start:end]
            except (IndexError, TypeError, ValueError):
                pass
        fragment = fragment.strip()
        if fragment:
            yield fragment, bbox, page


def _bbox_union(a: List[float], b: List[float]) -> List[float]:
    """Union two ``[left, bottom, right, top]`` PDF-point boxes."""
    return [min(a[0], b[0]), min(a[1], b[1]),
            max(a[2], b[2]), max(a[3], b[3])]


def _vertical_gap(a: List[float], b: List[float]) -> float:
    """Smallest vertical edge distance between two bottom-left-origin boxes."""
    return min(abs(a[1] - b[3]), abs(b[1] - a[3]))


def _caption_vertical_gap(picture: List[float], label: List[float], *, same_page=True) -> float:
    """A caption crossing the image's top or bottom edge has no whitespace gap.

    A label inside a composite plate or in a different column still needs its
    distance to the edge. Treating every vertical overlap as zero makes all
    such captions tie, irrespective of their horizontal positions (#353).
    """
    crosses_bottom = label[1] < picture[1] <= label[3] <= picture[3]
    crosses_top = picture[1] <= label[1] <= picture[3] < label[3]
    if same_page and (crosses_bottom or crosses_top) and _horizontal_overlap(picture, label) > 0:
        return 0.0
    return _vertical_gap(picture, label)


def _horizontal_overlap(a: List[float], b: List[float]) -> float:
    return max(0.0, min(a[2], b[2]) - max(a[0], b[0]))


def _is_bare_figure_label(text: str) -> bool:
    """True for ``FIGURE 8`` / ``Plate IV.`` with no descriptive prose."""
    match = (_CHAPTER_FIGURE_CAPTION_RE.match(text or "")
             or _FIGURE_NUMBER_IN_CAPTION_RE.match(text or ""))
    if not match:
        return False
    return not (text[match.end():].strip(" \t\r\n.:;,-\u2013\u2014"))


def _caption_kind(text: str) -> Optional[str]:
    """Classify selected/candidate text without judging its ownership."""
    if not (text or "").strip():
        return None
    if _is_bare_figure_label(text):
        return "bare_label"
    if parse_figure_number(text):
        return "prose_caption"
    return "unlabelled_caption"


def caption_evidence_summary(figure: Dict) -> Dict:
    """Normalize persisted caption evidence, including legacy artifacts.

    This is intentionally not caption association: it does no text or geometry
    search and makes no new ownership decision. Build/operator tooling and the
    thin server use the same compatibility interpretation of facts already in
    a figure record.
    """
    caption = figure.get("caption_text") or figure.get("caption") or ""
    source = figure.get("caption_source")
    page_distance = figure.get("caption_page_distance")
    if page_distance is None:
        figure_page = figure.get("page")
        caption_page = figure.get("caption_page")
        if figure_page is not None and caption_page is not None:
            try:
                page_distance = int(caption_page) - int(figure_page)
            except (TypeError, ValueError):
                page_distance = None

    status = figure.get("caption_status")
    confidence = figure.get("caption_confidence")
    kind = figure.get("caption_kind")
    if status not in {"bound", "uncertain", "unbound"}:
        if not caption:
            status = "unbound"
            confidence = None
        elif page_distance not in (None, 0):
            status = "uncertain"
            confidence = confidence or "low"
        else:
            status = "bound"
            if confidence is None:
                confidence = (
                    "high" if source == "docling_caption_link" else
                    "medium" if source in {
                        "heuristic_proximity", "plate_legend",
                        "plate_legend_reconciled",
                        "plate_legend_sequence_reconciled",
                        "facing_page_plate_legend",
                    } else None
                )

    return {
        "caption_status": status,
        "caption_confidence": confidence,
        "caption_page_distance": page_distance,
        "caption_kind": kind if kind is not None else ("unknown" if caption else None),
        # Association confidence and source completeness are independent.
        # Neither a label nor a complete stored string proves the source's
        # entire caption was recovered (#322).
        "caption_completeness": figure.get("caption_completeness") or "unverified",
    }


def _join_caption_parts(label: str, body: str) -> str:
    """Join a standalone figure label to its prose without doubled stops."""
    label = (label or "").rstrip()
    body = (body or "").lstrip()
    punctuation = (".", ":", ";", "-", "\u2013", "\u2014")
    separator = " " if label.endswith(punctuation) else ". "
    return f"{label}{separator}{body}"


_CAPTION_COMPONENT_MAX_GAP_PTS = 24.0
_PANEL_CONTINUATION_MAX_GAP_PTS = 36.0
_HEURISTIC_OVERRIDE_MARGIN_PTS = 24.0
_CROSS_PAGE_OWNER_MAX_GAP_PTS = 180.0
_CROSS_PAGE_OWNER_MIN_AREA_RATIO = 0.20
_CAPTION_EVIDENCE_TEXT_LIMIT = 600


def _picture_owns_text(picture, item) -> bool:
    """Structural child membership, independent of a layout label (#322)."""
    if picture is None:
        return False
    parent = getattr(item, "parent", None)
    return bool(getattr(picture, "self_ref", None) and
                getattr(parent, "cref", None) == picture.self_ref)


def _wrapped_caption_label(label_bbox, body_bbox) -> bool:
    """A narrow label cell wraps above and below a wider prose line."""
    return (
        label_bbox[3] >= body_bbox[3] - 2
        and label_bbox[1] <= body_bbox[1] + 2
        and label_bbox[2] - label_bbox[0] < .5 * (body_bbox[2] - body_bbox[0])
        and _horizontal_overlap(label_bbox, body_bbox) > 0
    )


def _join_label_and_body(label, body, label_bbox, body_bbox):
    """Restore label/body/tail order when one cell wraps another (#322)."""
    match = _FIGURE_NUMBER_IN_CAPTION_RE.match(label)
    if match and _wrapped_caption_label(label_bbox, body_bbox):
        # E.g. "FIGURE 4 bar 1 mm." encloses a separate prose line ending
        # "Scale". The tail belongs after that prose, not before it.
        opener, tail = label[:match.end()], label[match.end():].strip()
        return _join_caption_parts(opener, " ".join(x for x in (body, tail) if x))
    return _join_caption_parts(label, body)


def _caption_bodies(document, page: int, picture=None) -> List[Tuple[str, List[float]]]:
    """Caption-labelled or explicitly picture-owned prose on one page."""
    out = []
    for item in getattr(document, "texts", None) or []:
        if _item_label(item) != "caption" and not (
            _item_label(item) == "text" and _picture_owns_text(picture, item)
        ):
            continue
        for text, bbox, item_page in _text_fragments(item):
            if item_page == page:
                out.append((text, bbox))
    return out


def _body_after_label(document, page: int, label_bbox: List[float], picture=None):
    """Return a tightly adjacent caption body printed below a bare label."""
    matches = []
    for text, bbox in _caption_bodies(document, page, picture):
        # In bottom-left coordinates a body printed below the label has a top
        # no higher than the label's bottom. Tolerate two points of overlap for
        # layout-model rounding, but do not jump into an unrelated paragraph.
        gap = label_bbox[1] - bbox[3]
        if gap < -2.0 or gap > _CAPTION_COMPONENT_MAX_GAP_PTS:
            continue
        if _horizontal_overlap(label_bbox, bbox) <= 0:
            continue
        matches.append((gap, text, bbox))
    return min(matches, default=None, key=lambda row: row[0])


def _complete_panel_caption(
    document, page: int, caption_bbox: List[float], caption_text: str,
):
    """Join adjacent text fragments that extend a panel declaration.

    Docling sometimes links the short title line as ``caption`` and emits the
    immediately following ``A, ...; B, ...`` continuation as ordinary
    ``text``. Appending arbitrary nearby text would turn the first body
    paragraph into caption evidence, so this path requires three independent
    signals: same page, overlapping/tightly adjacent geometry, and a complete
    multi-panel declaration that adds labels to the selected fragments.

    More than one continuation is possible when a long caption wraps across
    separately classified text cells. The loop is bounded by the finite text
    fragments and accepts a fragment only when the parsed label set grows.
    Returns ``None`` when no completion was made, otherwise the completed text
    and union bbox.
    """
    current_text = caption_text
    current_bbox = caption_bbox
    completed = None
    while True:
        current_labels = {
            panel["label"] for panel in parse_panels_from_caption(current_text)
        }
        matches = []
        for item in getattr(document, "texts", None) or []:
            for text, bbox, item_page in _text_fragments(item):
                if item_page != page or _FIGURE_NUMBER_IN_CAPTION_RE.match(text):
                    continue
                gap = current_bbox[1] - bbox[3]
                if gap < -2.0 or gap > _PANEL_CONTINUATION_MAX_GAP_PTS:
                    continue
                if _horizontal_overlap(current_bbox, bbox) <= 0:
                    continue
                combined = _join_caption_parts(current_text, text)
                combined_panels = parse_panels_from_caption(combined)
                combined_labels = {panel["label"] for panel in combined_panels}
                if not combined_labels > current_labels:
                    continue
                added = combined_labels - current_labels
                # Once a complete set is already present, an abbreviation in
                # the following body paragraph (``E. mitra``) must not extend
                # A--D to a fictitious panel E. Comma/paren/range syntax is
                # explicit; a period-only extension is accepted only when it
                # opens the adjacent fragment itself.
                added_kinds = {
                    panel["kind"] for panel in combined_panels
                    if panel["label"] in added
                }
                if current_labels and added_kinds == {"period"}:
                    next_label = chr(ord(max(current_labels)) + 1)
                    if not re.match(
                        rf"^\s*(?:\(\s*)?{next_label}(?:\s*\))?\.", text,
                    ):
                        continue
                matches.append((gap, text, bbox, combined))
        if not matches:
            break
        _gap, _text, bbox, current_text = min(
            matches, key=lambda row: row[0],
        )
        current_bbox = _bbox_union(current_bbox, bbox)
        if len(parse_panels_from_caption(current_text)) >= 2:
            completed = (current_text, current_bbox)
    return completed


def _label_before_body(document, page: int, body_bbox: List[float]):
    """Return a tightly adjacent figure-caption opener above its body.

    The opener can be a bare ``FIG. 3`` or a short title such as ``FIG. 79.
    Species name``. Docling sometimes links the following panel description
    to the picture instead of that opener; geometry is the evidence that they
    are parts of one caption.
    """
    matches = []
    for item in getattr(document, "texts", None) or []:
        for text, bbox, item_page in _text_fragments(item):
            if item_page != page or not _FIGURE_NUMBER_IN_CAPTION_RE.match(text):
                continue
            gap = bbox[1] - body_bbox[3]
            if not _wrapped_caption_label(bbox, body_bbox) and (
                gap < -2.0 or gap > _CAPTION_COMPONENT_MAX_GAP_PTS
            ):
                continue
            if _horizontal_overlap(bbox, body_bbox) <= 0:
                continue
            matches.append((gap, text, bbox))
    return min(matches, default=None, key=lambda row: row[0])


def _substantial_picture_owns_candidate(
    document, current_picture, current_bbox: List[float], page: int,
    candidate_bbox: List[float], candidate_number: Optional[str] = None,
) -> bool:
    """Whether a next-page label has a materially better picture on its page.

    Cross-page captions are real in historical plate layouts, so a blanket
    ban would buy precision by silently discarding evidence. The unsafe case
    is narrower: a heuristic reaches onto page N+1 even though that page has a
    substantial picture adjacent to the label. In that case the local picture
    is the better owner and the cross-page candidate is retained only as
    rejected evidence.
    """
    current_area = _bbox_area(current_bbox)
    for picture in getattr(document, "pictures", None) or []:
        if picture is current_picture:
            continue
        prov = getattr(picture, "prov", None) or []
        if not prov:
            continue
        bbox, picture_page = _prov_to_bbox_and_page(prov[0])
        if bbox is None or picture_page != page:
            continue
        if _bbox_area(bbox) < current_area * _CROSS_PAGE_OWNER_MIN_AREA_RATIO:
            continue
        distance = _caption_vertical_gap(bbox, candidate_bbox)
        if distance < _HEURISTIC_OVERRIDE_MARGIN_PTS:
            # No competing caption can improve this gap by the required margin.
            return True
        if distance <= _CROSS_PAGE_OWNER_MAX_GAP_PTS:
            # A page can begin with the previous image's caption and then
            # contain a separately captioned image. The local image must not
            # veto that earlier caption when a distinct caption is materially
            # closer to it. Use the same gap and margin as the structural-link
            # override below; ambiguous alternatives retain the existing veto.
            owns_other_caption = False
            for item in getattr(document, "texts", None) or []:
                for text, other_bbox, other_page in _text_fragments(item):
                    if other_page != page:
                        continue
                    number = parse_figure_number(text)
                    if (not number or number == candidate_number
                            or _horizontal_overlap(bbox, other_bbox) <= 0):
                        continue
                    other_distance = _caption_vertical_gap(bbox, other_bbox)
                    if (other_distance <= _CAPTION_COMPONENT_MAX_GAP_PTS
                            and distance - other_distance
                            >= _HEURISTIC_OVERRIDE_MARGIN_PTS):
                        owns_other_caption = True
                        break
                if owns_other_caption:
                    break
            if owns_other_caption:
                continue
            return True
    return False


def _caption_candidate(
    *, text: str, page: Optional[int], bbox: Optional[List[float]],
    source: str, picture_page: Optional[int], distance: Optional[float],
    confidence: str, fragments=None,
) -> Dict:
    figure_number = parse_figure_number(text)
    figure_number_source = "caption_start" if figure_number else None
    if not figure_number and source == "docling_caption_link":
        figure_number = parse_structural_caption_number(text)
        if figure_number:
            figure_number_source = "docling_caption_link_embedded_ocr_label"
    caption_kind = _caption_kind(text)
    if figure_number and caption_kind == "unlabelled_caption":
        caption_kind = "prose_caption"
    return {
        # Internal copy used for the selected caption. Candidate evidence is
        # bounded below, but that must not truncate the canonical artifact.
        "_full_caption_text": text,
        "caption_text": text[:_CAPTION_EVIDENCE_TEXT_LIMIT],
        "caption_fragments": [
            {**part, "text": part["text"][:_CAPTION_EVIDENCE_TEXT_LIMIT],
             "text_truncated": len(part["text"]) > _CAPTION_EVIDENCE_TEXT_LIMIT}
            for part in (fragments or [{"text": text, "bbox": bbox, "page": page}])
        ],
        "caption_completeness": "unverified",
        "caption_page": page,
        "caption_bbox": bbox,
        "caption_source": source,
        "caption_kind": caption_kind,
        "figure_number": figure_number,
        "figure_number_source": figure_number_source,
        "page_distance": (
            page - picture_page
            if page is not None and picture_page is not None else None
        ),
        "distance_pts": round(distance, 3) if distance is not None else None,
        "confidence": confidence,
        "chosen": False,
        "rejection_reason": None,
    }


def _caption_on_picture_row(document, picture, picture_bbox, page, candidate) -> bool:
    """Recognize a labelled side caption beside adjacent extracted panels.

    A layout model may split A/B into two picture objects and link the left
    panel to body prose below it. Follow only a tightly adjacent same-row
    picture chain; a caption in a different row is not competing evidence.
    """
    bbox = candidate.get("caption_bbox")
    if not bbox or candidate.get("page_distance") != 0 or not candidate.get("figure_number"):
        return False

    def aligned(other):
        overlap = max(0, min(picture_bbox[3], other[3]) - max(picture_bbox[1], other[1]))
        height = min(picture_bbox[3] - picture_bbox[1], other[3] - other[1])
        return height > 0 and overlap / height >= .75

    def side_gap(a, b):
        return max(a[0] - b[2], b[0] - a[2], 0)

    if not aligned(bbox):
        return False
    remaining = []
    for peer in getattr(document, "pictures", None) or []:
        if peer is picture or not getattr(peer, "prov", None):
            continue
        peer_bbox, peer_page = _prov_to_bbox_and_page(peer.prov[0])
        if peer_page == page and peer_bbox and aligned(peer_bbox):
            remaining.append(peer_bbox)
    row = list(picture_bbox)
    while True:
        adjacent = [b for b in remaining if side_gap(row, b) <= _CAPTION_COMPONENT_MAX_GAP_PTS]
        if not adjacent:
            break
        for peer_bbox in adjacent:
            row = _bbox_union(row, peer_bbox)
            remaining.remove(peer_bbox)
    # A side caption has its own column; ordinary prose inside the plot's
    # horizontal span cannot win merely through overlapping vertical bounds.
    return (_horizontal_overlap(row, bbox) <= 2
            and side_gap(row, bbox) <= _CAPTION_COMPONENT_MAX_GAP_PTS)


# ---------------------------------------------------------------------------
# Figure classification and deduplication
# ---------------------------------------------------------------------------

# PDF point heuristics. A full US Letter page is ~612×792 pts ≈ 485k pts²;
# A4 is ~595×842 pts ≈ 501k pts². We default to ~500k so these thresholds
# describe reasonable fractions of a page even without knowing the exact
# size — override ``page_area_pts`` when you do.
_DEFAULT_PAGE_AREA_PTS = 500_000
_MIN_FIGURE_AREA_FRAC = 0.03   # below 3% of page area + no caption → graphical
_MIN_FIGURE_DIM_PTS = 50       # below 50pt in either dim → graphical regardless


def _bbox_area(bbox: Optional[List[float]]) -> float:
    if not bbox or len(bbox) != 4:
        return 0.0
    return max(0.0, bbox[2] - bbox[0]) * max(0.0, bbox[3] - bbox[1])


def _bbox_iou(a: List[float], b: List[float]) -> float:
    """Intersection over **union** — "are these two boxes the same box?".

    The right measure for *redundancy*, because it punishes a size
    difference: a panel nested inside its parent scores low here however
    completely it is contained, so it is not mistaken for a duplicate crop
    of it.

    That distinction is what makes :func:`dedupe_figures`' second stage
    reachable at all (#207). Both stages used to share
    :func:`_bbox_overlap_fraction`, which divides by the *smaller* box and is
    therefore symmetric: a contained panel scored 1.0, tripping the 0.5
    redundancy threshold and being discarded before the 0.8 containment test
    could ever classify it. `FIGURE_TYPE_SUBPANEL` was consequently never
    assigned — no figure among the 420 in the reference corpuscle carried it.
    """
    if not (a and b and len(a) == 4 and len(b) == 4):
        return 0.0
    ix0, iy0 = max(a[0], b[0]), max(a[1], b[1])
    ix1, iy1 = min(a[2], b[2]), min(a[3], b[3])
    if ix1 <= ix0 or iy1 <= iy0:
        return 0.0
    inter = (ix1 - ix0) * (iy1 - iy0)
    union = _bbox_area(a) + _bbox_area(b) - inter
    return inter / union if union else 0.0


def _bbox_overlap_fraction(a: List[float], b: List[float]) -> float:
    """Intersection area / smaller bbox area — "does one contain the other?".

    Asymmetric in effect: a box fully inside another scores 1.0 regardless of
    how much larger the parent is. That is the right measure for the
    whole-figure-plus-subpanels test and the wrong one for redundancy, which
    is what :func:`_bbox_iou` is for."""
    if not (a and b and len(a) == 4 and len(b) == 4):
        return 0.0
    ix0 = max(a[0], b[0])
    iy0 = max(a[1], b[1])
    ix1 = min(a[2], b[2])
    iy1 = min(a[3], b[3])
    if ix1 <= ix0 or iy1 <= iy0:
        return 0.0
    inter = (ix1 - ix0) * (iy1 - iy0)
    area_a = _bbox_area(a)
    area_b = _bbox_area(b)
    smaller = min(area_a, area_b) if area_a and area_b else 0.0
    if smaller == 0:
        return 0.0
    return inter / smaller


# Figure-type strings emitted in figures.json. Consumers (MCP tools, the
# HTML report, downstream analytic queries) filter on these.
FIGURE_TYPE_FIGURE = "figure"
FIGURE_TYPE_PLATE = "plate"
FIGURE_TYPE_SUBPANEL = "subpanel"
FIGURE_TYPE_GRAPHICAL = "graphical_element"
FIGURE_TYPE_UNCLASSIFIED = "unclassified"

# Types backed by enough evidence to appear in default figure retrieval.
# This is a property of the built record rather than an MCP implementation
# detail: the server and offline fidelity scorer must make the same cut.
# Keep the review-bucket types in figures.json, but require an explicit
# include_all request before returning them as ordinary figure evidence.
EVIDENCE_FIGURE_TYPES = frozenset({
    FIGURE_TYPE_FIGURE,
    FIGURE_TYPE_PLATE,
    FIGURE_TYPE_SUBPANEL,
})


# Bbox coordinates are quantised to this many points before two items are
# called "the same position". Loose enough for sub-point jitter between pages,
# tight enough that two different figures never collide.
_POSITION_TOLERANCE_PTS = 12

# A position recurring on at least this many pages is running furniture. No
# real figure in the 35-document reference corpus repeats a position even
# twice; the journal logo in its one born-digital paper repeats on 24 of 25
# pages. The gap is wide enough that the exact value is not delicate.
_FURNITURE_RECURRENCE_PAGES = 5


def _position_key(bbox):
    """Quantised bbox, for asking whether two items sit in the same place."""
    if not bbox or len(bbox) != 4:
        return None
    return tuple(round(v / _POSITION_TOLERANCE_PTS) for v in bbox)


# This is only the minimum for collecting candidate legend entries. Caption
# count alone cannot establish that the figures share one image (#336).
_MIN_PLATE_LEGEND_ENTRIES = 2
PLATE_ASSOCIATION_POLICY = "source-local-caption-and-appendix-ids-v3"

# A legend line *opens* with the label of the figure it describes. A line that
# merely mentions a figure number somewhere in its middle is a cross-reference,
# and a monograph is full of them: species headings ("Plate XX, figures 1, 2"),
# parenthetical pointers ("text-figs. 52, 53"), citations of other people's
# plates ("figured by Bigelow (1911b, Pl. 21)"). Reading those as legend
# entries put 34 spurious figures into one 226-page monograph — each one a
# *different* figure's image served under the cross-referenced number, which
# is worse than not finding the figure at all.
#
# The lookahead is what separates "Fig. 53" from "figured by": the number has
# to follow the label immediately, with only punctuation between.
_LEGEND_OPENER = re.compile(
    r"""^[\s._\-\u2013\u2014\u00b7\u2022]*
        (?:text[\s\-]*)?                # Totton's "Text-figure 53"
        (?:fig|figg|figs|figur|figure|figures|figuren|abb|abbildung)
        \s*\.?\s*
        (?=[\dIVXLCMivxlcm])
    """,
    re.IGNORECASE | re.VERBOSE,
)
_FUZZY_PLATE_LEGEND_OPENER = re.compile(
    r"^[\s._\-\u2013\u2014\u00b7\u2022]*"
    r"(?:fics?|frc|fi(?:\d{1,3})?|puc)\s*[.,]\s*"
    r"(?=[\dIVXLCMivxlcm])",
    re.IGNORECASE,
)


def plate_legend_entries(page_texts: List[Dict]) -> List[Dict]:
    """Legend lines on one page, each naming a different figure (#203).

    ``page_texts`` is ``[{"text": str, "bbox": [...]}, ...]`` for a single
    page, in document order.

    Historical plates carry several separately-numbered engravings under one
    legend, printed as a run of lines:

        Fig. 31.   Agalmopsis elegans Sars.
        Fig. 32.   Schwimmglocke.
        Fig. 33.   Deckstück.
        ...

    docling emits those as separate text items and extracts the plate itself
    as a *single* picture. Caption association then binds whichever labelled
    line is vertically nearest — on the page this was written for, the bare
    "Fig. 36." at the foot — and the other five figures exist nowhere in the
    output. Nine such pages in one monograph of the reference corpus.

    Only lines that *open* with a figure label count — see
    ``_LEGEND_OPENER``. On a page carrying an explicit ``PLATE N`` heading,
    the measured OCR-damaged ``Fic.``/``Fics.`` forms are accepted as well and
    each entry retains ``plate_number_context`` for exact facing-page matching.
    Without those anchors the scan reads every
    cross-reference in running prose as a legend entry, which is how a page
    of ordinary text under the heading "Plate XX, figures 1, 2" came to serve
    its one text-figure a second time as "figure 20".

    Returns one entry per distinct figure number, in the order the numbers
    appear. Empty when the page carries fewer than
    ``_MIN_PLATE_LEGEND_ENTRIES`` distinct numbers, which is the ordinary
    case of a page with one figure and its caption.
    """
    # A plate heading is strong page-level context for two otherwise unsafe
    # operations: accepting measured OCR-damaged ``Fic.`` openers and binding
    # a caption-only leaf to the correspondingly numbered plate on the next
    # leaf. Preserve the number on every entry so expansion can require that
    # exact match rather than guessing from adjacency alone.
    plate_number_context = next((
        parse_figure_number(" ".join((item.get("text") or "").split()))
        for item in page_texts
        if _PLATE_CAPTION_RE.match(
            " ".join((item.get("text") or "").split())
        )
    ), None)

    seen = {}
    for t in page_texts:
        text = " ".join((t.get("text") or "").split())
        if not _LEGEND_OPENER.match(text) and not (
            plate_number_context and _FUZZY_PLATE_LEGEND_OPENER.match(text)
        ):
            continue
        grouped_entries = caption_figure_entries(text)
        for entry in grouped_entries:
            num = entry["figure_number"]
            if num in seen:
                continue
            seen[num] = {
                **entry,
                "caption_bbox": t.get("bbox"),
            }
            if plate_number_context:
                seen[num]["plate_number_context"] = plate_number_context
            if len(grouped_entries) > 1:
                # Keep the shared source-block evidence, not just the count
                # of independently opened captions elsewhere on this page.
                seen[num]["caption_group_numbers"] = [
                    grouped["figure_number"] for grouped in grouped_entries
                ]
    if len(seen) < _MIN_PLATE_LEGEND_ENTRIES:
        return []
    return list(seen.values())


def _withhold_following_image_captions(plate, entries, following):
    """Refuse an ambiguous ordinary caption as evidence of a shared plate.

    A prose-captioned figure and another caption on its page can precede an
    uncaptioned image on the next page (#336). Neither adjacency nor the
    number of captions proves image ownership. Preserve the competing text
    as rejected evidence; only a structural link can bind that next image.
    Explicit plate context and a source block jointly naming the host and
    child remain independent shared-plate evidence.
    """
    number = str(plate.get("figure_number") or "")
    if (not number or not _bbox_area(plate.get("bbox"))
            or plate.get("caption_status") != "bound"
            or plate.get("caption_page") != plate.get("page")
            or _caption_kind(plate.get("caption_text") or "") != "prose_caption"
            or _PLATE_CAPTION_RE.match(plate.get("caption_text") or "")
            or any(entry.get("plate_number_context") for entry in entries)):
        return entries
    if not any(entry["figure_number"] == number for entry in entries):
        return entries

    retained = []
    for entry in entries:
        if (entry["figure_number"] == number
                or number in entry.get("caption_group_numbers", [])):
            retained.append(entry)
            continue
        competing = [
            item for item in following
            if _bbox_area(item.get("bbox")) >= (
                _bbox_area(plate.get("bbox")) * _CROSS_PAGE_OWNER_MIN_AREA_RATIO
            )
            and (
                (not item.get("figure_number") and not item.get("caption_text"))
                or (str(item.get("figure_number") or "") == entry["figure_number"]
                    and item.get("caption_source") == "docling_caption_link"
                    and item.get("caption_page") == plate.get("page"))
            )
        ]
        if not competing:
            retained.append(entry)
            continue
        evidence = _caption_candidate(
            text=entry["caption_text"], page=plate.get("page"),
            bbox=entry.get("caption_bbox"), source="plate_legend",
            picture_page=plate.get("page"), distance=None, confidence="low",
        )
        evidence.pop("_full_caption_text", None)
        evidence["rejection_reason"] = "separate_caption_with_following_picture"
        evidence["competing_docling_indices"] = [
            item.get("docling_idx") for item in competing
        ]
        candidates = plate.setdefault("caption_candidates", [])
        if evidence not in candidates:
            # Chosen evidence stays first; a repeated pass must not duplicate
            # the rejection or grow a stored candidate list without bound.
            candidates[:] = [*candidates[:4], evidence]
    return retained


def _append_plate_legend_siblings(
    out: List[Dict],
    plate: Dict,
    entries: List[Dict],
    *,
    existing_numbers,
    caption_page: int,
    caption_source: str,
    caption_page_distance: int,
) -> None:
    """Append one image-sharing record per not-yet-represented legend entry."""
    already = {str(number) for number in existing_numbers if number is not None}
    for entry in entries:
        if entry["figure_number"] in already:
            continue
        evidence = _caption_candidate(
            text=entry["caption_text"],
            page=caption_page,
            bbox=entry.get("caption_bbox"),
            source=caption_source,
            picture_page=plate.get("page"),
            distance=(
                _vertical_gap(plate["bbox"], entry["caption_bbox"])
                if caption_page_distance == 0
                and plate.get("bbox") and entry.get("caption_bbox") else None
            ),
            confidence="medium",
        )
        evidence["chosen"] = True
        evidence.pop("_full_caption_text", None)
        sibling = dict(plate)
        sibling.update({
            "figure_number": entry["figure_number"],
            "figure_number_source": caption_source,
            "caption_text": entry["caption_text"],
            "caption_page": caption_page,
            "caption_bbox": entry.get("caption_bbox"),
            "caption_source": caption_source,
            "caption_kind": _caption_kind(entry["caption_text"]),
            "caption_status": "bound",
            "caption_confidence": "medium",
            "caption_page_distance": caption_page_distance,
            "caption_candidates": [evidence],
            "shares_image_with": plate.get("docling_idx"),
            "figure_type": FIGURE_TYPE_FIGURE,
        })
        out.append(sibling)
        already.add(entry["figure_number"])


def expand_plate_figures(items: List[Dict], legends: Dict) -> List[Dict]:
    """Give a plate one record per figure its legend names (#203).

    ``legends`` maps page number to the result of :func:`plate_legend_entries`.

    The records **share the plate's image and bbox** — the individual
    engravings are not cropped out, because locating them needs OCR of the
    lettering printed on the plate itself and that is a separate problem. What
    this fixes is retrieval: asking for "Fig. 33" returned nothing at all, and
    now returns the plate that contains it, carrying Fig. 33's own caption and
    number instead of a sibling's.

    When the legend and picture counts agree but the extracted assignments
    contain a duplicate and omit another legend number, the lower-confidence
    duplicate is reassigned to the missing entry. This handles grouped caption
    blocks without inventing or deleting a picture. Otherwise, this only
    expands a page whose legend names *more* figures than were extracted from
    it. A caption-only preceding leaf may expand the next page only when its
    explicit ``PLATE N`` heading matches exactly one ``PLATE N`` host there.
    `shares_image_with` marks added siblings so a consumer can tell that
    several records pointing at one file is deliberate rather than duplication.
    """
    by_page = {}
    for it in items:
        by_page.setdefault(it.get("page"), []).append(it)

    out: List[Dict] = []
    for it in items:
        out.append(it)
    for page, entries in legends.items():
        on_page = by_page.get(page) or []
        # Plate identifiers and the figures engraved on that plate occupy
        # different namespaces even when their Arabic values coincide
        # (Plate X contains Fig. 10). A ``PLATE N`` host is the shared image,
        # not evidence that child figure N already exists.
        on_page_figures = [
            item for item in on_page
            if not _PLATE_CAPTION_RE.match(item.get("caption_text") or "")
        ]

        # Collected legends often sit below the *next* page's pictures while
        # their first lines finish the preceding page's plate. If an entry's
        # exact number already exists on page N-1, enrich that record instead
        # of assigning the previous figure to the current page's image.
        current_entries = []
        previous = by_page.get(page - 1) or []
        for entry in entries:
            prior = next((
                item for item in previous
                if str(item.get("figure_number") or "") == entry["figure_number"]
                # Plate N and Figure N are separate identities.  A following
                # page's Figure N legend may enrich a bare Figure N, but it
                # must never replace the same-page PLATE N evidence on a
                # plate host merely because the Arabic values coincide.
                and item.get("figure_type") != FIGURE_TYPE_PLATE
                and not _PLATE_CAPTION_RE.match(
                    item.get("caption_text") or ""
                )
            ), None)
            if prior is None:
                current_entries.append(entry)
                continue
            if _caption_kind(entry["caption_text"]) != "prose_caption" \
                    or _caption_kind(prior.get("caption_text") or "") == "prose_caption":
                continue
            old_candidates = prior.get("caption_candidates") or []
            for candidate in old_candidates:
                candidate["chosen"] = False
                if not candidate.get("rejection_reason"):
                    candidate["rejection_reason"] = "less_complete_caption_evidence"
            evidence = _caption_candidate(
                text=entry["caption_text"],
                page=page,
                bbox=entry.get("caption_bbox"),
                source="facing_page_plate_legend",
                picture_page=prior.get("page"),
                distance=None,
                confidence="medium",
            )
            evidence["chosen"] = True
            evidence.pop("_full_caption_text", None)
            prior.update({
                "caption_text": entry["caption_text"],
                "caption_page": page,
                "caption_bbox": entry.get("caption_bbox"),
                "caption_source": "facing_page_plate_legend",
                "caption_kind": "prose_caption",
                "caption_status": "bound",
                "caption_confidence": "medium",
                "caption_page_distance": 1,
                "caption_candidates": [evidence, *old_candidates][:5],
            })
        entries = current_entries
        if not entries:
            continue

        if not on_page:
            # Some monographs print the complete legend on the leaf before a
            # full-page plate. Adjacency alone is ambiguous, so require the
            # legend page's explicit plate heading to equal exactly one bare
            # plate label on the following page.
            contexts = {
                str(entry.get("plate_number_context"))
                for entry in entries if entry.get("plate_number_context")
            }
            following = by_page.get(page + 1) or []
            matches = [
                item for item in following
                if len(contexts) == 1
                and str(item.get("figure_number") or "") in contexts
                and _PLATE_CAPTION_RE.match(item.get("caption_text") or "")
            ]
            if len(matches) == 1:
                _append_plate_legend_siblings(
                    out,
                    matches[0],
                    entries,
                    existing_numbers=(
                        item.get("figure_number") for item in following
                        if not _PLATE_CAPTION_RE.match(
                            item.get("caption_text") or ""
                        )
                    ),
                    caption_page=page,
                    caption_source="preceding_page_plate_legend",
                    caption_page_distance=-1,
                )
            continue

        # Exact-count reconciliation. A grouped caption can describe three
        # pictures while Docling links two of them to the same nearby label.
        # Only repair a complete bijection: the legend count equals the picture
        # count and every surplus item maps to exactly one missing number.
        if len(entries) == len(on_page_figures):
            entry_by_number = {e["figure_number"]: e for e in entries}
            grouped = {}
            reassignable = []
            for item in on_page_figures:
                number = str(item.get("figure_number") or "")
                if number not in entry_by_number:
                    reassignable.append(item)
                    continue
                grouped.setdefault(number, []).append(item)

            confidence_rank = {"high": 0, "medium": 1, "low": 2, None: 3}
            source_rank = {
                "docling_caption_link": 0,
                "heuristic_proximity": 1,
                "plate_legend": 2,
            }
            for duplicates in grouped.values():
                duplicates.sort(key=lambda item: (
                    confidence_rank.get(item.get("caption_confidence"), 4),
                    source_rank.get(item.get("caption_source"), 9),
                ))
                reassignable.extend(duplicates[1:])

            missing = [
                entry for entry in entries
                if entry["figure_number"] not in grouped
            ]
            if missing and len(missing) == len(reassignable):
                while missing:
                    choices = []
                    for item in reassignable:
                        for entry in missing:
                            distance = (
                                _vertical_gap(item["bbox"], entry["caption_bbox"])
                                if item.get("bbox") and entry.get("caption_bbox")
                                else float("inf")
                            )
                            choices.append((distance, item, entry))
                    _distance, item, entry = min(choices, key=lambda row: row[0])
                    caption_text = entry["caption_text"]
                    caption_bbox = entry.get("caption_bbox")
                    fragments = None
                    old_text = item.get("caption_text") or ""
                    old_bbox = item.get("caption_bbox")
                    if (old_text and not parse_figure_number(old_text)
                            and item.get("caption_source") == "docling_caption_link"
                            and old_bbox and caption_bbox
                            and _wrapped_caption_label(caption_bbox, old_bbox)):
                        # Number reconciliation must not discard the linked
                        # prose lying between a label and its wrapped scale
                        # tail. Preserve both pieces as source evidence (#322).
                        fragments = [
                            {"text": caption_text, "bbox": caption_bbox, "page": page},
                            {"text": old_text, "bbox": old_bbox, "page": page},
                        ]
                        caption_text = _join_label_and_body(
                            caption_text, old_text, caption_bbox, old_bbox,
                        )
                        caption_bbox = _bbox_union(caption_bbox, old_bbox)
                    old_candidates = item.get("caption_candidates") or []
                    for candidate in old_candidates:
                        candidate["chosen"] = False
                        if not candidate.get("rejection_reason"):
                            candidate["rejection_reason"] = (
                                "superseded_by_plate_legend_reconciliation"
                            )
                    evidence = _caption_candidate(
                        text=caption_text,
                        page=page,
                        bbox=caption_bbox,
                        source="plate_legend_reconciled",
                        picture_page=page,
                        distance=(
                            _vertical_gap(item["bbox"], entry["caption_bbox"])
                            if item.get("bbox") and entry.get("caption_bbox")
                            else None
                        ),
                        confidence="medium",
                        fragments=fragments,
                    )
                    evidence["chosen"] = True
                    evidence.pop("_full_caption_text", None)
                    item.setdefault("figure_number_raw", item.get("figure_number"))
                    item.setdefault("caption_text_raw", item.get("caption_text") or "")
                    item.update({
                        "figure_number": entry["figure_number"],
                        "figure_number_source": "plate_legend_reconciled",
                        "caption_text": caption_text,
                        "caption_fragments": evidence["caption_fragments"],
                        "caption_completeness": "unverified",
                        "caption_page": page,
                        "caption_bbox": caption_bbox,
                        "caption_source": "plate_legend_reconciled",
                        "caption_kind": _caption_kind(caption_text),
                        "caption_status": "bound",
                        "caption_confidence": "medium",
                        "caption_page_distance": 0,
                        "caption_candidates": [evidence, *old_candidates][:5],
                    })
                    reassignable.remove(item)
                    missing.remove(entry)

        if len(entries) <= len(on_page_figures):
            continue
        # The plate is the largest picture on the page; the legend describes
        # what is drawn on it.
        plate = max(on_page, key=lambda x: _bbox_area(x.get("bbox")))
        entries = _withhold_following_image_captions(
            plate, entries, by_page.get(page + 1) or [],
        )
        if len(entries) <= len(on_page_figures):
            continue
        _append_plate_legend_siblings(
            out,
            plate,
            entries,
            existing_numbers=(
                item.get("figure_number") for item in on_page_figures
            ),
            caption_page=page,
            caption_source="plate_legend",
            caption_page_distance=0,
        )
    return out


def reconcile_plate_legend_numbers(
    figures: List[Dict], missing_figures: List[Dict],
) -> int:
    """Repair a narrowly evidenced OCR-truncated number in a plate legend.

    This runs only after the running-text missing-figure scan. A correction
    requires all of the following: at least five records sharing one plate;
    removing one outlier leaves a consecutive run with exactly one gap; that
    gap is independently present in ``missing_figures``; and the outlier is a
    prefix of the missing number (for example OCR ``3`` where the sequence and
    running text both say ``34``). Source text and the raw number are retained.
    """
    missing_numbers = {
        str(item.get("figure_number"))
        for item in (missing_figures or []) if item.get("figure_number")
    }
    if not missing_numbers:
        return 0

    hosts = {
        f.get("figure_id"): f
        for f in figures if f.get("figure_id")
    }
    groups = {}
    for figure in figures:
        shared = figure.get("shares_image_with")
        if shared is None or figure.get("caption_source") != "plate_legend":
            continue
        groups.setdefault(shared, []).append(figure)
    for shared, siblings in groups.items():
        host = hosts.get(f"docling_{shared}")
        if host is not None:
            siblings.insert(0, host)

    repaired = 0
    for group in groups.values():
        if len(group) < 5:
            continue
        for outlier in group:
            raw = str(outlier.get("figure_number") or "")
            if not raw.isdigit():
                continue
            remaining = {
                int(str(item.get("figure_number")))
                for item in group if item is not outlier
                and str(item.get("figure_number") or "").isdigit()
            }
            if len(remaining) != len(group) - 1 or len(remaining) < 4:
                continue
            span = set(range(min(remaining), max(remaining) + 1))
            gap = span - remaining
            if len(span) != len(remaining) + 1 or len(gap) != 1:
                continue
            expected = str(next(iter(gap)))
            if expected not in missing_numbers or not expected.startswith(raw):
                continue

            old_caption = outlier.get("caption_text") or ""
            match = _FIGURE_NUMBER_IN_CAPTION_RE.match(old_caption)
            corrected_caption = old_caption
            if match:
                corrected_caption = (
                    old_caption[:match.start(1)] + expected
                    + old_caption[match.end(1):]
                )
            old_candidates = outlier.get("caption_candidates") or []
            for candidate in old_candidates:
                candidate["chosen"] = False
                if not candidate.get("rejection_reason"):
                    candidate["rejection_reason"] = (
                        "superseded_by_plate_legend_sequence_reconciliation"
                    )
            evidence = _caption_candidate(
                text=corrected_caption,
                page=outlier.get("caption_page") or outlier.get("page"),
                bbox=outlier.get("caption_bbox"),
                source="plate_legend_sequence_reconciled",
                picture_page=outlier.get("page"),
                distance=None,
                confidence="medium",
            )
            evidence["chosen"] = True
            evidence.pop("_full_caption_text", None)
            outlier.update({
                "figure_number": expected,
                "figure_number_raw": raw,
                "figure_number_source": "plate_legend_sequence_reconciled",
                "caption_text": corrected_caption,
                "caption_text_raw": old_caption,
                "caption_source": "plate_legend_sequence_reconciled",
                "caption_kind": _caption_kind(corrected_caption),
                "caption_status": "bound",
                "caption_confidence": "medium",
                "caption_page_distance": 0,
                "caption_candidates": [evidence, *old_candidates][:5],
            })
            missing_numbers.remove(expected)
            repaired += 1
            break
    return repaired


def furniture_positions(items: List[Dict]) -> frozenset:
    """Page positions that recur often enough to be running furniture.

    A journal masthead, a rule, an ORCID icon: printed at the same place on
    every page. A figure is not. This is the evidence that lets
    :func:`classify_figure` trust a caption on a small item without also
    trusting one that the caption-proximity heuristic wrongly attached to a
    logo — which it does, giving the masthead of one paper in the reference
    corpus the caption and number of a real figure.
    """
    pages_at = {}
    for it in items:
        key = _position_key(it.get("bbox"))
        if key is None:
            continue
        pages_at.setdefault(key, set()).add(it.get("page"))
    return frozenset(k for k, pages in pages_at.items()
                     if len(pages) >= _FURNITURE_RECURRENCE_PAGES)


def classify_figure(item: Dict, page_area_pts: float = _DEFAULT_PAGE_AREA_PTS,
                    recurring: frozenset = frozenset()) -> str:
    """Classify one raw figure item into a ``figure_type``.

    ``item`` is the in-memory dict the two-pass extractor builds per picture:
    it carries ``bbox``, ``caption_text``, and ``figure_number``. The
    classifier never touches the saved image — it can be re-run on
    ``figures.json`` after the fact.

    Rules (first match wins):

    * **graphical_element** — bbox smaller than 50×50 pts OR below 3% of
      page area with no caption. Matches the journal-header/footer/logo
      furniture docling loves to extract from modern PDFs.
    * **plate** — caption starts with "Plate N" / "Pl. N" / "Tafel N" /
      "Planche N". Historical papers' non-figure non-furniture content
      lives here.
    * **figure** — has a caption AND a parseable figure number AND
      reasonable size; OR has a caption and reasonable size even without
      a parseable number (non-standard prefix, unsupported language).
    * **unclassified** — reasonable size but no caption at all.
      Kept but flagged for the HTML report's manual-review section.
    """
    bbox = item.get("bbox")
    w = (bbox[2] - bbox[0]) if bbox and len(bbox) == 4 else 0
    h = (bbox[3] - bbox[1]) if bbox and len(bbox) == 4 else 0
    area = _bbox_area(bbox)
    caption = item.get("caption_text") or ""
    fig_num = item.get("figure_number")

    # A small item is furniture *unless* the page tells us otherwise. A caption
    # carrying a parseable figure number is that evidence, and it is strong:
    # journal furniture does not get numbered by its own publisher.
    #
    # This matters more than the size of the exception suggests, because
    # `figure_type` is what the served surface filters on — `_REAL_FIGURE_TYPES`
    # in `mcpsrv/tools/figures.py` excludes `graphical_element` from every tool
    # that returns figures. Misclassifying a real figure does not merely
    # mislabel it; it makes it unreachable.
    #
    # Measured against the gold set, four figures were condemned this way,
    # among them Vanhoeffen 1906 Fig. 11 — an engraved nectophore 49 pts wide
    # against a 50 pt floor, captioned "Fig. 11." and numbered. No figure was
    # wrongly promoted: publisher furniture in the reference corpus is either
    # uncaptioned or, where caption-proximity wrongly attached one, caught by
    # the recurrence rule below.
    numbered = bool(caption and fig_num) and _position_key(bbox) not in recurring
    if (w and h and (w < _MIN_FIGURE_DIM_PTS or h < _MIN_FIGURE_DIM_PTS)
            and not numbered):
        return FIGURE_TYPE_GRAPHICAL
    if area and area < _MIN_FIGURE_AREA_FRAC * page_area_pts and not caption:
        return FIGURE_TYPE_GRAPHICAL

    if _PLATE_CAPTION_RE.match(caption):
        return FIGURE_TYPE_PLATE

    if caption and fig_num:
        return FIGURE_TYPE_FIGURE

    # Captioned items without a parseable figure number are still figures if
    # they have reasonable size — e.g. non-standard caption prefixes that the
    # regex doesn't cover, or captions in an unsupported language.
    if caption and area and area > _MIN_FIGURE_AREA_FRAC * page_area_pts:
        return FIGURE_TYPE_FIGURE

    return FIGURE_TYPE_UNCLASSIFIED


def _sort_by_reading_order(items: List[Dict]) -> List[Dict]:
    """Sort figure panels by approximate reading order — top row first,
    left-to-right within row.

    docling bboxes are PDF bottom-left origin, so ``bbox[3]`` (``t``, top)
    has the highest y on the page. We bucket top-y to the nearest 30 pts
    so panels in the same visual row sort together despite sub-pixel
    jitter from caption-box alignment, then break ties by ``bbox[0]``
    (left edge). This matches how panels are labelled A/B/C/D in
    scientific figures — A is top-left, B is top-right (or below A if
    vertical), C follows in the next row, etc.
    """
    def key(p):
        bb = p.get("bbox") or [0, 0, 0, 0]
        l, b, r, t = bb
        row_bucket = -round(t / 30) * 30  # negative → higher y sorts first
        return (row_bucket, l)
    return sorted(items, key=key)


def dedupe_figures(items: List[Dict]) -> List[Dict]:
    """Merge redundant crops, label multi-panel figures by position.

    Two modes per figure-number group:

    * **Coequal panels** (no one bbox encompasses the others) — the common
      PLOS-style case where Figure 3 is really 4 separate panel images
      labelled A/B/C/D. After removing overlap-duplicate crops, we sort
      the survivors by :func:`_sort_by_reading_order` and assign
      ``panel_letter = "a", "b", "c", …`` accordingly. Each panel keeps
      ``figure_type = "figure"`` — they're all real figures. The filenames
      become ``fig_3_a.png``, ``fig_3_b.png``, … (see
      :func:`compose_figure_filename`).
    * **Whole-figure + subpanels** — one bbox encompasses the others
      (overlap ≥ 80% of each sibling's area). The encompassing item is
      the primary (``figure_type = "figure"``, filename ``fig_3.png``);
      the contained items are reclassified as
      ``figure_type = "subpanel"`` with position-derived panel_letters.

    Items classified upstream as ``graphical_element`` or
    ``unclassified`` are **not** grouped by figure-number, even if the
    caption-proximity heuristic accidentally attached a figure label to
    them. This prevents the Siebert 2011 case where a 19×19 PLOS badge
    near Figure 1's caption ended up filed as ``fig_1_panel_b.png``.

    Returns a new list. Input order is preserved for items that weren't
    grouped; grouped items appear in reading order.
    """
    if not items:
        return items
    from collections import defaultdict

    # Keyed on (page, namespace, number), not number alone (#205). Both tests below
    # compare bounding boxes, and a bbox carries no page — so two figures at
    # similar coordinates on *different* pages were being read as redundant
    # crops of one another and one of them dropped.
    #
    # That is not a corner case in this material. A document that is its own
    # translation prints "Fig. 4" once in the original and again in the
    # translation, and the two are genuinely different figures; Carre 1969
    # loses nine of twenty-two figures that way. Every legitimate grouping
    # this function performs — coequal panels, whole-figure plus subpanels —
    # is within a single page, so narrowing the key costs nothing. The namespace
    # keeps Plate X from deleting its image-sharing child Figure 10 merely
    # because both canonicalize to number 10.
    by_num: Dict[tuple, List[Dict]] = defaultdict(list)
    passthrough: List[Dict] = []
    for it in items:
        num = it.get("figure_number")
        ftype = it.get("figure_type")
        # Only real figures and plates participate in dedup + panel
        # assignment. Graphical elements that happened to latch onto a
        # figure_number via the caption-proximity heuristic keep their
        # downgraded classification.
        if num and str(num) and ftype in (FIGURE_TYPE_FIGURE, FIGURE_TYPE_PLATE):
            number_namespace = (
                "plate" if ftype == FIGURE_TYPE_PLATE else "figure"
            )
            by_num[(it.get("page"), number_namespace, str(num))].append(it)
        else:
            passthrough.append(it)

    kept: List[Dict] = list(passthrough)

    for (_page, _number_namespace, num), group in by_num.items():
        if len(group) == 1:
            kept.append(group[0])
            continue

        # Step 1: remove overlap-duplicate crops. Sort largest-area first
        # and keep an item only if it doesn't overlap > 50% with any
        # already-kept item. This eliminates the whole-figure + per-panel-
        # crop duplication docling sometimes emits.
        sorted_group = sorted(group, key=lambda x: -_bbox_area(x.get("bbox")))
        unique: List[Dict] = []
        for cand in sorted_group:
            if any(
                _bbox_iou(cand.get("bbox"), u.get("bbox")) > 0.5
                for u in unique
            ):
                logger.debug(
                    "Figure dedup: dropping docling_%s (Fig %s) "
                    "as overlap-duplicate",
                    cand.get("docling_idx"), num,
                )
                continue
            unique.append(cand)

        if len(unique) == 1:
            kept.append(unique[0])
            continue

        # Step 2: detect the whole-figure overview case. One bbox
        # encompasses every sibling (overlap ≥ 80% measured against the
        # sibling's bbox, so the overview's extra padding doesn't matter).
        largest = max(unique, key=lambda x: _bbox_area(x.get("bbox")))
        non_largest = [u for u in unique if u is not largest]
        encompassed = sum(
            1 for u in non_largest
            if _bbox_overlap_fraction(largest.get("bbox"), u.get("bbox")) > 0.8
        )
        has_whole = non_largest and encompassed >= len(non_largest)

        if has_whole:
            # Primary = largest (no panel letter); others are subpanels
            # with position-derived letters.
            ordered_panels = _sort_by_reading_order(non_largest)
            kept.append(largest)
            for idx, panel in enumerate(ordered_panels):
                panel["figure_type"] = FIGURE_TYPE_SUBPANEL
                panel["primary_figure_docling_idx"] = largest.get("docling_idx")
                panel["panel_letter"] = chr(ord("a") + idx)
                kept.append(panel)
        else:
            # Coequal panels. Sort by reading order, assign a, b, c, d, …
            # All keep figure_type = "figure".
            ordered = _sort_by_reading_order(unique)
            for idx, panel in enumerate(ordered):
                panel["panel_letter"] = chr(ord("a") + idx)
            kept.extend(ordered)

    return kept


# ---------------------------------------------------------------------------
# File-naming policy
# ---------------------------------------------------------------------------

_NAME_SAFE_RE = re.compile(r"[^a-z0-9]+")


def _slug(s: str) -> str:
    return _NAME_SAFE_RE.sub("_", (s or "").lower()).strip("_")


def compose_figure_filename(item: Dict) -> str:
    """Return a semantic filename for a classified figure item.

    Filename convention matches how the paper labels its figures:

    * Single-item figure → ``fig_{number}.png``
    * Multi-panel coequal figure (Fig 3 A/B/C/D) → ``fig_{number}_{letter}.png``
      (each panel is its own image, ``figure_type = "figure"``)
    * Whole-figure + contained subpanels:
      - whole → ``fig_{number}.png`` (``figure_type = "figure"``, no letter)
      - subpanels → ``fig_{number}_{letter}.png`` (``figure_type = "subpanel"``)
    * ``plate`` with number → ``plate_{number}.png`` (+ ``_{letter}`` if panelled)
    * ``figure`` / ``plate`` missing number → ``fig_docling_{idx}.png``
    * ``graphical_element`` → ``_graphic_{idx}.png`` (leading underscore
      sorts these separately from real content in a directory listing)
    * ``unclassified`` → ``_unclassified_{idx}.png``

    A collision-guard in the caller appends ``_docling_{idx}`` when a
    composed filename is already taken.
    """
    ftype = item.get("figure_type") or FIGURE_TYPE_UNCLASSIFIED
    idx = item.get("docling_idx")
    num = item.get("figure_number")
    letter = item.get("panel_letter")

    if ftype == FIGURE_TYPE_FIGURE:
        if num and letter:
            return f"fig_{num}_{letter}.png"
        return f"fig_{num}.png" if num else f"fig_docling_{idx}.png"
    if ftype == FIGURE_TYPE_PLATE:
        if num and letter:
            return f"plate_{num}_{letter}.png"
        return f"plate_{num}.png" if num else f"plate_docling_{idx}.png"
    if ftype == FIGURE_TYPE_SUBPANEL:
        if num and letter:
            return f"fig_{num}_{letter}.png"
        return f"_subpanel_{idx}.png"
    if ftype == FIGURE_TYPE_GRAPHICAL:
        return f"_graphic_{idx}.png"
    return f"_unclassified_{idx}.png"


def extract_caption_info(picture, document) -> Dict:
    """Return the selected caption and the evidence used to select it.

    Tries in order:

    1. ``picture.captions`` — docling's own caption linker; when it
       succeeds, the TextItem it points to is strong structural evidence.
    2. Proximity heuristic — scan provenance-level text fragments on the same
       page as the picture for one whose text starts with a figure-label prefix
       ("Figure", "Fig.", "Abb.", "Pl.", "Рис."), then pick the one whose
       bbox is vertically closest. Provenance-level is important: docling can
       merge body text from page N and a ``FIGURE 8`` label from page N+1 into
       one item whose full text does not begin with the label.
    3. For a bare label, bind a tightly adjacent docling ``caption`` item so
       ``caption_text`` contains the prose as well as the number.
    4. Consider the immediately following page for historical facing-page
       captions, but reject a heuristic candidate when a substantial picture
       on that page is a materially better owner.
    5. Nothing — return empty caption fields so downstream code can tell
       the caption genuinely wasn't found rather than silently blank.

    ``caption_candidates`` keeps the bounded chosen/rejected evidence. A weak
    cross-page choice is explicitly ``caption_status == "uncertain"`` rather
    than looking like an ordinary caption in the artifact or MCP response.
    """
    info: Dict = {
        "caption_text": "",
        "caption_page": None,
        "caption_bbox": None,
        "bbox_coord_system": None,
        "caption_source": None,
        "caption_kind": None,
        "caption_status": "unbound",
        "caption_confidence": None,
        "caption_page_distance": None,
        "caption_candidates": [],
        "caption_fragments": [],
        "caption_completeness": "unverified",
        "figure_number": None,
        "figure_number_source": None,
    }

    pic_prov = getattr(picture, "prov", None) or []
    pic_bbox, pic_page = (
        _prov_to_bbox_and_page(pic_prov[0]) if pic_prov else (None, None)
    )
    candidates: List[Dict] = []

    # --- Path 1: docling's own caption linker ---
    caps = getattr(picture, "captions", None)
    if caps:
        try:
            target = caps[0].resolve(document)
            fragments = list(_text_fragments(target))
            if fragments:
                # Prefer the provenance fragment on the picture's own page.
                text, bbox, page = min(
                    fragments,
                    key=lambda row: (
                        0 if pic_page is not None and row[2] == pic_page else 1,
                        abs(row[2] - pic_page) if pic_page is not None else 0,
                    ),
                )
                parts = [{"text": text, "bbox": bbox, "page": page,
                          "item_ref": getattr(target, "self_ref", None)}]
                if _is_bare_figure_label(text):
                    body = _body_after_label(document, page, bbox, picture)
                    if body:
                        _gap, body_text, body_bbox = body
                        parts.append({"text": body_text, "bbox": body_bbox, "page": page})
                        number = parse_figure_number(text)
                        text = (
                            _caption_entry_for_number(body_text, number)
                            or _join_caption_parts(text, body_text)
                        )
                        bbox = _bbox_union(bbox, body_bbox)
                elif not parse_figure_number(text):
                    label = _label_before_body(document, page, bbox)
                    if label:
                        _gap, label_text, label_bbox = label
                        parts.insert(0, {"text": label_text, "bbox": label_bbox, "page": page})
                        text = _join_label_and_body(label_text, text, label_bbox, bbox)
                        bbox = _bbox_union(label_bbox, bbox)
                completion = _complete_panel_caption(
                    document, page, bbox, text,
                )
                if completion:
                    text, bbox = completion
                distance = (
                    _caption_vertical_gap(pic_bbox, bbox, same_page=page == pic_page)
                    if pic_bbox is not None else None
                )
                confidence = (
                    "high" if pic_page is None or page == pic_page else "medium"
                )
                candidates.append(_caption_candidate(
                    text=text,
                    page=page,
                    bbox=bbox,
                    source="docling_caption_link",
                    picture_page=pic_page,
                    distance=distance,
                    confidence=confidence,
                    fragments=parts,
                ))
        except Exception as e:
            logger.debug("docling caption resolve failed: %s", e)

    # --- Path 2: proximity candidates over provenance-level fragments ---
    if pic_page is not None and pic_bbox is not None:
        for text_item in getattr(document, "texts", None) or []:
            for text, bbox, page in _text_fragments(text_item):
                if page != pic_page and page != pic_page + 1:
                    continue
                if not _FIGURE_NUMBER_IN_CAPTION_RE.match(text):
                    continue
                candidate_text = text
                candidate_bbox = bbox
                parts = [{"text": text, "bbox": bbox, "page": page,
                          "item_ref": getattr(text_item, "self_ref", None)}]
                if _is_bare_figure_label(text):
                    body = _body_after_label(document, page, bbox, picture)
                    if body:
                        _gap, body_text, body_bbox = body
                        parts.append({"text": body_text, "bbox": body_bbox, "page": page})
                        number = parse_figure_number(text)
                        candidate_text = (
                            _caption_entry_for_number(body_text, number)
                            or _join_caption_parts(text, body_text)
                        )
                        candidate_bbox = _bbox_union(bbox, body_bbox)
                completion = _complete_panel_caption(
                    document, page, candidate_bbox, candidate_text,
                )
                if completion:
                    candidate_text, candidate_bbox = completion
                page_distance = page - pic_page
                confidence = "medium" if page_distance == 0 else "low"
                candidate = _caption_candidate(
                    text=candidate_text,
                    page=page,
                    bbox=candidate_bbox,
                    source="heuristic_proximity",
                    picture_page=pic_page,
                    # Ownership follows the opener's anchor, not the extent
                    # of panel text appended below it.
                    distance=_caption_vertical_gap(pic_bbox, bbox, same_page=page_distance == 0),
                    confidence=confidence,
                    fragments=parts,
                )
                if page_distance and _substantial_picture_owns_candidate(
                    document, picture, pic_bbox, page, bbox,
                    candidate["figure_number"],
                ):
                    candidate["rejection_reason"] = (
                        "substantial_picture_on_caption_page"
                    )
                candidates.append(candidate)

    viable = [c for c in candidates if c["rejection_reason"] is None]
    if viable:
        source_rank = {"docling_caption_link": 0, "heuristic_proximity": 1}
        chosen = min(
            viable,
            key=lambda c: (
                abs(c["page_distance"] or 0),
                source_rank.get(c["caption_source"], 9),
                c["distance_pts"] if c["distance_pts"] is not None else float("inf"),
            ),
        )
        geometry_override = False
        row_override = False
        if chosen["caption_kind"] == "unlabelled_caption" and pic_bbox is not None:
            side_captions = [candidate for candidate in viable if
                             _caption_on_picture_row(document, picture, pic_bbox,
                                                     pic_page, candidate)]
            if side_captions:
                chosen = min(side_captions, key=lambda c: c["distance_pts"] or 0)
                row_override = True
        # A structural link is strong evidence, not an oracle. Dense pages can
        # link the lower picture to the preceding figure's caption. Override
        # it only when a same-page heuristic candidate names a different
        # figure, sits within the caption-component gap, and is materially
        # closer. This is the measured Totton Fig. 78/79 failure; the margin
        # prevents small layout-model jitter from defeating a valid link.
        if chosen["caption_source"] == "docling_caption_link" \
                and chosen["distance_pts"] is not None:
            chosen_number = parse_figure_number(chosen["_full_caption_text"])
            closer = [
                candidate for candidate in viable
                if candidate["caption_source"] == "heuristic_proximity"
                and candidate["page_distance"] == 0
                and candidate["distance_pts"] is not None
                and candidate["distance_pts"] <= _CAPTION_COMPONENT_MAX_GAP_PTS
                and parse_figure_number(candidate["_full_caption_text"])
                and parse_figure_number(candidate["_full_caption_text"])
                != chosen_number
                and chosen["distance_pts"] - candidate["distance_pts"]
                >= _HEURISTIC_OVERRIDE_MARGIN_PTS
            ]
            if closer:
                chosen = min(closer, key=lambda c: c["distance_pts"])
                geometry_override = True
        chosen["chosen"] = True
        for candidate in viable:
            if candidate is not chosen:
                candidate["rejection_reason"] = (
                    "labelled_caption_on_same_picture_row"
                    if row_override and candidate["caption_source"] == "docling_caption_link" else
                    "materially_closer_same_page_candidate"
                    if geometry_override
                    and candidate["caption_source"] == "docling_caption_link"
                    else "lower_ranked_candidate"
                )
        info.update({
            "caption_text": chosen["_full_caption_text"],
            "caption_fragments": chosen["caption_fragments"],
            "caption_completeness": chosen["caption_completeness"],
            "caption_page": chosen["caption_page"],
            "caption_bbox": chosen["caption_bbox"],
            "bbox_coord_system": "pdf_pts_bottom_left",
            "caption_source": chosen["caption_source"],
            "caption_kind": chosen["caption_kind"],
            "caption_status": (
                "uncertain" if chosen["confidence"] == "low" else "bound"
            ),
            "caption_confidence": chosen["confidence"],
            "caption_page_distance": chosen["page_distance"],
            "figure_number": chosen["figure_number"],
            "figure_number_source": chosen["figure_number_source"],
        })
    # Keep the strongest few candidates. This is enough to audit the decision
    # without putting every caption on a dense page into every figure record.
    candidates.sort(key=lambda c: (
        not c["chosen"],
        abs(c["page_distance"] or 0),
        c["distance_pts"] if c["distance_pts"] is not None else float("inf"),
    ))
    for candidate in candidates:
        candidate.pop("_full_caption_text", None)
    info["caption_candidates"] = candidates[:5]
    return info


# ---------------------------------------------------------------------------
# Pass 3a: OCR-based panel / embedded-figure ROI detection
# (dev_docs/OVERVIEW.md "Figure pipeline")
# ---------------------------------------------------------------------------

# Single capital letter used as a panel label, tolerates optional wrapping
# punctuation (``(A)``, ``A.``, ``[A]``). We match on cleaned OCR tokens.
_OCR_PANEL_LABEL_RE = re.compile(r"^[\(\[]?\s*([A-Z])\s*[\)\]]?\.?$")
_OCR_FIGURE_LABEL_RE = re.compile(
    r"^[\(\[]?\s*(\d+(?:\.\d+)?[A-Za-z]?)\s*[\)\]]?[.,:]?$",
)

# Embedded "Fig. N" string — used to detect compound images containing
# multiple labelled figures. Uppercase to support historical variants.
_OCR_EMBEDDED_FIG_RE = re.compile(r"^(?:fig(?:ure|\.?)|рис(?:унок|\.?))$", re.IGNORECASE)


def _ocr_figure_tokens(image_path: Path, upscale: int = 3,
                       min_conf: int = 30) -> List[Dict]:
    """Run Tesseract in sparse-text mode on a figure image.

    Upscales the image by ``upscale``× first — most figure panels are
    rendered at screen resolution (~100 DPI); Tesseract's accuracy on
    small isolated letters improves dramatically with higher input
    resolution. Bboxes are scaled back to the original image's pixel
    coordinate system.

    Returns ``[{text, conf, bbox_px: [x0, y0, x1, y1]}]`` for each token
    whose confidence exceeds ``min_conf``. Errors return ``[]`` so the
    caller just records "no labels found" rather than crashing.
    """
    try:
        import pytesseract
        from PIL import Image
    except ImportError:
        return []
    try:
        img = Image.open(image_path)
    except Exception:
        return []
    if upscale != 1:
        img = img.resize((img.width * upscale, img.height * upscale))
    try:
        data = pytesseract.image_to_data(
            img, output_type=pytesseract.Output.DICT, config="--psm 11",
        )
    except Exception as e:
        logger.debug("OCR failed for %s: %s", image_path, e)
        return []

    out: List[Dict] = []
    for i, text in enumerate(data["text"]):
        text_s = (text or "").strip()
        if not text_s:
            continue
        try:
            conf = int(data["conf"][i])
        except (TypeError, ValueError):
            conf = -1
        if conf < min_conf:
            continue
        x0 = data["left"][i] / upscale
        y0 = data["top"][i] / upscale
        w = data["width"][i] / upscale
        h = data["height"][i] / upscale
        out.append({
            "text": text_s,
            "conf": conf,
            "bbox_px": [int(x0), int(y0), int(x0 + w), int(y0 + h)],
        })
    return out


def _extract_label_candidates(
    tokens: List[Dict],
    *,
    expected_labels: List[str] | None = None,
    target_kind: str = "panel",
) -> List[Dict]:
    """Return OCR tokens that can locate caption-declared regions.

    Lettered panels and numbered figures deliberately use different
    recognizers. Bare numbers would be far too permissive on an ordinary
    chart, so they are considered only for a grouped plate whose caption has
    already supplied an exact allow-list of figure numbers (#203).
    """
    expected = {str(label) for label in (expected_labels or [])}
    expected_casefold = {label.casefold(): label for label in expected}
    matcher = (
        _OCR_FIGURE_LABEL_RE if target_kind == "figure"
        else _OCR_PANEL_LABEL_RE
    )
    out: List[Dict] = []
    for tok in tokens:
        m = matcher.match(tok["text"])
        if not m:
            continue
        label = m.group(1)
        if expected:
            label = expected_casefold.get(label.casefold())
            if label is None:
                continue
        out.append({
            "label": label,
            "conf": tok["conf"],
            "bbox_px": tok["bbox_px"],
        })
    return out


def _approximate_panel_rois(
    image_size_px: tuple,
    labels: List[Dict],
    expected_labels: List[str],
    *,
    target_kind: str = "panel",
) -> List[Dict]:
    """Compute approximate ROIs from detected label bboxes.

    The caller provides the image's pixel size and a list of OCR-detected
    labels (each with its bbox and label letter), plus the caption's
    expected label set. We emit one ROI per expected label:

    * If OCR found the label, seed the ROI at the label's bbox and
      extend to neighbouring labels / image edges via reading-order
      partitioning.
    * If OCR missed the label but OCR found other labels, interpolate
      its position geometrically (evenly space missing labels within
      the gaps).

    If NO labels were detected by OCR we emit zero ROIs — the caller
    marks the figure's ``pass3_status = "no_labels_found"``. That's a
    quality signal rather than an error; downstream can still use
    ``panels_from_caption`` for text-only queries.

    Reading-order partitioning is a simple heuristic — good for regular
    grids (2×N, 1×N, N×1) and degrades gracefully to "full image" for
    a single detected label. Precise cutting (panels that don't form a
    grid) is Pass 3b's job.
    """
    W, H = image_size_px
    if not labels:
        return []

    # Map detected labels to their bboxes (first-occurrence wins if OCR
    # reports a duplicate — should be rare).
    detected = {}
    for lbl in labels:
        detected.setdefault(lbl["label"], lbl)

    # Sort detected labels in reading order.
    ordered_det = _sort_by_reading_order([
        {"bbox": [d["bbox_px"][0], H - d["bbox_px"][3], d["bbox_px"][2], H - d["bbox_px"][1]], **d}
        for d in detected.values()
    ])
    # Reading order with PIL top-left-origin (we flipped above for the
    # reading-order helper). Strip the flip helper's synthesised "bbox".
    ordered_det = [{"label": d["label"], "conf": d["conf"], "bbox_px": d["bbox_px"]}
                   for d in ordered_det]

    # Determine image partition scheme by labels' arrangement.
    # Simplest rule: if all labels on roughly the same y (row), split
    # horizontally; if same x (column), split vertically; else 2×2 grid
    # if exactly 4 labels; else one ROI per label using nearest-neighbour
    # partition.
    n = len(ordered_det)
    rois: List[Dict] = []

    def panel_roi(i: int) -> List[int]:
        """For a detected label at position i in reading order, compute
        a rectangle that covers "this label's area" approximately."""
        lbl = ordered_det[i]
        # The label's own bbox is a seed; extend it outward until we hit
        # the midpoint to the next/prev label on its axis or the image
        # edge.
        x0, y0, x1, y1 = lbl["bbox_px"]
        prev_label = ordered_det[i - 1] if i > 0 else None
        next_label = ordered_det[i + 1] if i < n - 1 else None

        # x bounds
        left = 0
        right = W
        if prev_label and prev_label["bbox_px"][1] < y1 and prev_label["bbox_px"][3] > y0:
            # Same-row predecessor: left edge is midpoint in x
            left = (prev_label["bbox_px"][2] + x0) // 2
        if next_label and next_label["bbox_px"][1] < y1 and next_label["bbox_px"][3] > y0:
            right = (x1 + next_label["bbox_px"][0]) // 2

        # y bounds — labels in different rows set the y split
        top = 0
        bottom = H
        for j, other in enumerate(ordered_det):
            if j == i:
                continue
            ob = other["bbox_px"]
            # Row above this label's y range
            if ob[3] <= y0 and ob[3] > top:
                top = (ob[3] + y0) // 2
            if ob[1] >= y1 and ob[1] < bottom:
                bottom = (y1 + ob[1]) // 2

        return [int(left), int(top), int(right), int(bottom)]

    for i, lbl in enumerate(ordered_det):
        roi = {
            "type": target_kind,
            "label": lbl["label"],
            "roi_px": panel_roi(i),
            "source": "ocr:tesseract",
            "ocr_confidence": lbl["conf"],
            "label_bbox_px": lbl["bbox_px"],
        }
        if target_kind == "figure":
            roi["figure_number"] = lbl["label"]
        rois.append(roi)

    # Report expected-but-not-detected labels as stub ROIs for
    # observability. No roi_px — the crop-on-demand tool can fall back
    # to returning the whole image + caption description for these.
    detected_letters = {r["label"] for r in rois}
    for exp in expected_labels:
        if exp not in detected_letters:
            roi = {
                "type": target_kind,
                "label": exp,
                "roi_px": None,
                "source": "expected_from_caption",
            }
            if target_kind == "figure":
                roi["figure_number"] = exp
            rois.append(roi)

    return rois


_VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE = 0.80
_VISION_FIGURE_DISCOVERY_MAX_REGION_IOU = 0.90
_DISCOVERED_FIGURE_NUMBER_RE = re.compile(r"^[1-9]\d{0,2}[a-z]?$", re.IGNORECASE)


def _normalize_vision_figure_discovery(backend_rois: List[Dict]) -> Dict:
    """Validate unconditioned number candidates from one bare plate.

    This is intentionally stricter than caption-conditioned ROI matching.
    A candidate needs a simple Arabic figure number, a region, and high model
    confidence. At least two distinct numbers must survive, because the claim
    being materialized is that one plate image contains multiple engravings.
    All returned candidates retain the acceptance decision and reason.
    """
    candidates = []
    eligible = []
    for index, roi in enumerate(backend_rois):
        emitted_type = roi.get("type")
        raw_number = (
            roi.get("figure_number")
            if emitted_type == "embedded_figure" else roi.get("label")
            if emitted_type == "panel" else None
        )
        raw_number = str(raw_number or "").strip()
        number = raw_number.rstrip(".,").lower()
        try:
            confidence = float(roi.get("confidence") or 0.0)
        except (TypeError, ValueError):
            confidence = 0.0
        region = roi.get("bbox_px")
        candidate = {
            "candidate_index": index,
            "emitted_type": emitted_type,
            "figure_number_raw": raw_number or None,
            "figure_number": (
                number if _DISCOVERED_FIGURE_NUMBER_RE.fullmatch(number) else None
            ),
            "roi_px": region,
            "confidence": confidence,
            "source": roi.get("source"),
            "coordinate_provenance": roi.get("coordinate_provenance"),
            "accepted": False,
            "rejection_reason": None,
        }
        if emitted_type not in {"embedded_figure", "panel"}:
            candidate["rejection_reason"] = "unsupported_output_type"
        elif candidate["figure_number"] is None:
            candidate["rejection_reason"] = "unsupported_number_format"
        elif not (isinstance(region, list) and len(region) == 4) \
                or _bbox_area(region) <= 0:
            candidate["rejection_reason"] = "missing_or_degenerate_region"
        elif not 0.0 <= confidence <= 1.0:
            candidate["rejection_reason"] = "invalid_confidence"
        elif confidence < _VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE:
            candidate["rejection_reason"] = "below_confidence_threshold"
        else:
            eligible.append(candidate)
        candidates.append(candidate)

    # Qwen can impose a complete alphabetic panel grid on a plate that has no
    # such labels, then copy those invented cells to numeric embedded figures
    # at high self-reported confidence. This was observed as A-H and 1-8 with
    # identical boxes on a seven-figure plate. Confidence cannot veto that
    # failure; contradictory structure can. Keep every candidate as evidence,
    # but do not materialize a numeric region that duplicates one of at least
    # two unsupported alphabetic panel cells.
    alphabetic_panel_regions = [
        candidate["roi_px"] for candidate in candidates
        if candidate["emitted_type"] == "panel"
        and candidate["rejection_reason"] == "unsupported_number_format"
        and re.fullmatch(
            r"[A-Z]", candidate.get("figure_number_raw") or "", re.IGNORECASE
        )
        and isinstance(candidate.get("roi_px"), list)
        and len(candidate["roi_px"]) == 4
        and _bbox_area(candidate["roi_px"]) > 0
    ]
    if len(alphabetic_panel_regions) >= 2:
        for candidate in eligible:
            if any(
                _bbox_iou(candidate["roi_px"], panel_region)
                > _VISION_FIGURE_DISCOVERY_MAX_REGION_IOU
                for panel_region in alphabetic_panel_regions
            ):
                candidate["rejection_reason"] = "conflicting_panel_grid"
        eligible = [
            candidate for candidate in eligible
            if candidate["rejection_reason"] is None
        ]

    # One logical record per number. When the model emits a number twice,
    # retain the highest-confidence region and make the rejected duplicate
    # visible in the evidence rather than silently picking list order.
    accepted = []
    seen = set()
    for candidate in sorted(
        eligible,
        key=lambda item: (-item["confidence"], item["candidate_index"]),
    ):
        number = candidate["figure_number"]
        if number in seen:
            candidate["rejection_reason"] = "lower_confidence_duplicate"
            continue
        if any(
            _bbox_iou(candidate["roi_px"], prior["roi_px"])
            > _VISION_FIGURE_DISCOVERY_MAX_REGION_IOU
            for prior in accepted
        ):
            candidate["rejection_reason"] = "near_duplicate_region"
            continue
        seen.add(number)
        candidate["accepted"] = True
        accepted.append(candidate)

    if len(accepted) < 2:
        for candidate in accepted:
            candidate["accepted"] = False
            candidate["rejection_reason"] = "fewer_than_two_distinct_numbers"
        accepted = []

    accepted.sort(key=lambda item: item["candidate_index"])
    rois = [{
        "type": "figure",
        "label": candidate["figure_number"],
        "figure_number": candidate["figure_number"],
        "roi_px": candidate["roi_px"],
        "source": candidate["source"],
        "confidence": candidate["confidence"],
        "coordinate_provenance": candidate.get("coordinate_provenance"),
    } for candidate in accepted]
    return {
        "rois": rois,
        "figure_number_candidates": candidates,
        "minimum_confidence": _VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE,
        "pass3_status": (
            "discovery_materialized" if accepted
            else "discovery_insufficient_evidence"
        ),
    }


def detect_figure_rois_via_vision(
    image_path: Path,
    panels_from_caption: List[Dict],
    backend,
    caption_text: str = "",
    *,
    target_kind: str = "panel",
) -> Dict:
    """Pass 3b entry point — same contract as :func:`detect_figure_rois`
    but using a vision-language-model backend instead of Tesseract OCR.

    The backend argument is a :class:`vision.VisionBackend` (typically
    ``ClaudeVisionBackend`` during development, ``LocalVLMBackend`` in
    production on Bouchet). See ``pipeline.vision`` for the contract.

    Returns the same result shape as Pass 3a (so the pipeline step can
    write back into figures.json without branching): ``{rois: [...],
    pass3_status: ..., image_size_px: [...]}``. Additionally records
    ``pass3_backend`` on every ROI so downstream can tell where the
    annotation came from.

    ``target_kind="figure_discovery"`` is reserved for an explicitly admitted
    bare plate. It runs with no caption-derived allow-list, then requires at
    least two distinct, high-confidence Arabic number+bbox candidates and
    returns every accepted/rejected decision as ``figure_number_candidates``.

    Vision models also detect compounds — two or more sub-figures merged
    into one extracted image. When the backend returns panels with
    different ``parent_figure_index`` values, the ROIs array includes an
    ``embedded_figure`` entry per sub-figure in addition to the panels.
    """
    discovery_mode = target_kind == "figure_discovery"
    expected_labels = [str(p["label"]) for p in (panels_from_caption or [])]
    expected_casefold = {label.casefold(): label for label in expected_labels}
    if len(expected_labels) <= 1 and not discovery_mode:
        return {"rois": [], "pass3_status": "skipped_no_panels",
                "pass3_backend": backend.name}

    try:
        from PIL import Image
        with Image.open(image_path) as img:
            image_size = list(img.size)
    except Exception as e:
        logger.debug("Could not open %s for vision pass: %s", image_path, e)
        result = {"rois": [], "pass3_status": "image_open_failed",
                  "pass3_backend": backend.name}
        if discovery_mode:
            result.update({
                "figure_number_candidates": [],
                "minimum_confidence": _VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE,
            })
        return result

    try:
        backend_rois = backend.detect_figure_panels(
            image_path, caption_text, expected_labels,
        )
    except Exception as e:
        logger.warning("Vision backend %s failed on %s: %s",
                       backend.name, image_path.name, e)
        result = {
            "rois": [], "pass3_status": "vision_backend_failed",
            "pass3_backend": backend.name,
            # Persist the diagnosis: logs are easy to lose when Pass 3b
            # runs separately on a cluster, while figures.json is the
            # evidence artifact operators actually inspect (#269).
            "pass3_error": str(e)[:500],
        }
        if discovery_mode:
            result.update({
                "figure_number_candidates": [],
                "minimum_confidence": _VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE,
            })
        return result

    if not backend_rois:
        result = {"rois": [], "pass3_status": "no_labels_found",
                  "pass3_backend": backend.name,
                  "image_size_px": image_size}
        if discovery_mode:
            result.update({
                "figure_number_candidates": [],
                "minimum_confidence": _VISION_FIGURE_DISCOVERY_MIN_CONFIDENCE,
            })
        return result

    if discovery_mode:
        result = _normalize_vision_figure_discovery(backend_rois)
        result.update({
            "pass3_backend": backend.name,
            "image_size_px": image_size,
        })
        return result

    # Normalize to the figures.json rois schema. Panels carry the whole-
    # panel bbox as roi_px; label_bbox_px is added if the backend gave
    # us a separate letter-level bbox. Embedded-figure entries become
    # type=figure with a figure_number.
    out: List[Dict] = []
    for r in backend_rois:
        if r["type"] == "panel":
            label = str(r.get("label", ""))
            # Some models put visible plate numbers in ``panels`` rather than
            # ``embedded_figures``. For a grouped plate, accept only numbers
            # independently enumerated by the caption.
            if target_kind == "figure":
                label = expected_casefold.get(label.casefold())
                if label is None:
                    continue
                entry = {
                    "type": "figure",
                    "label": label,
                    "figure_number": label,
                    "roi_px": r.get("bbox_px"),
                    "source": r.get("source") or backend.name,
                    "confidence": r.get("confidence"),
                    "description_from_vision": r.get("description", ""),
                    "coordinate_provenance": r.get("coordinate_provenance"),
                }
                if r.get("label_bbox_px"):
                    entry["label_bbox_px"] = r["label_bbox_px"]
                out.append(entry)
                continue
            entry = {
                "type": "panel",
                "label": label,
                "roi_px": r.get("bbox_px"),
                "source": r.get("source") or backend.name,
                "confidence": r.get("confidence"),
                "description_from_vision": r.get("description", ""),
                "coordinate_provenance": r.get("coordinate_provenance"),
            }
            if r.get("parent_figure_index") is not None:
                entry["parent_figure_index"] = r["parent_figure_index"]
            if r.get("label_bbox_px"):
                entry["label_bbox_px"] = r["label_bbox_px"]
            out.append(entry)
        elif r["type"] == "embedded_figure":
            figure_number = str(r.get("figure_number") or "").strip()
            if target_kind == "figure" and figure_number:
                figure_number = expected_casefold.get(
                    figure_number.casefold(), figure_number,
                )
            entry = {
                "type": "figure",
                "figure_number": figure_number or None,
                "parent_figure_index": r.get("parent_figure_index"),
                "coordinate_provenance": r.get("coordinate_provenance"),
                "roi_px": r.get("bbox_px"),
                "source": r.get("source") or backend.name,
                "confidence": r.get("confidence"),
            }
            if figure_number:
                entry["label"] = figure_number
            out.append(entry)

    # Decide pass3_status from what the backend returned vs. expectations.
    if target_kind == "figure":
        detected_labels_list = [
            str(e.get("figure_number")) for e in out
            if e.get("type") == "figure" and e.get("figure_number")
        ]
    else:
        detected_labels_list = [
            e.get("label") for e in out
            if e.get("type") == "panel" and e.get("label")
        ]
    detected_labels = set(detected_labels_list)
    expected_set = set(expected_labels)
    if detected_labels >= expected_set:
        status = "completed"
    elif detected_labels:
        status = "partial_vision"
    else:
        status = "no_labels_found"

    # Compound detection. Three independent signals, any of which means
    # the image contains more than one figure:
    #   1. Vision returned multiple distinct ``parent_figure_index`` values
    #      (Claude recognised the split explicitly).
    #   2. Vision returned duplicate panel labels (e.g. two "A"s, two "B"s)
    #      — a single figure's panels are always unique, so duplicates
    #      mean two figures merged.
    #   3. Vision returned more panels than the caption expected — the
    #      extra panels must belong to a different figure that wasn't
    #      extracted separately.
    is_compound = False
    parent_indices = {e.get("parent_figure_index", 0) for e in out}
    if len(parent_indices) > 1:
        is_compound = True
    if len(detected_labels_list) != len(detected_labels):
        is_compound = True
    if len(detected_labels_list) > len(expected_set):
        is_compound = True
    # A grouped plate is already known to contain several figures. It must not
    # enter Pass 3c's *unexpected* compound-recovery path.
    if target_kind == "panel" and is_compound and status != "no_labels_found":
        # Record the compound-ness at the figure level so the caller can
        # decide whether to rename the file (fig_3-4.png). Renaming is
        # Phase 3c; for now we signal via the status suffix.
        status = status + "_compound"

    return {
        "rois": out,
        "pass3_status": status,
        "pass3_backend": backend.name,
        "image_size_px": image_size,
    }


def detect_figure_rois(
    image_path: Path,
    panels_from_caption: List[Dict],
    *,
    target_kind: str = "panel",
) -> Dict:
    """Pass 3a entry point for caption-declared regions in one image.

    Returns ``{"rois": [...], "pass3_status": ..., "ocr_token_count": ...}``.
    ``pass3_status`` is one of:

    * ``"skipped_no_panels"`` — caption declared no panels, so there was
      nothing to detect. OCR was not run.
    * ``"no_labels_found"`` — ran OCR, detected zero panel-label
      candidates. Returns empty rois[].
    * ``"partial_ocr"`` — detected some, but not all, of the caption's
      expected labels. rois[] includes both detected and expected-only
      panels.
    * ``"completed"`` — every caption-expected label was detected.

    ``target_kind`` keeps ordinary A/B/C panels separate from figures
    enumerated on one shared plate. Image OCR is skipped entirely when the
    caption declares fewer than two targets.
    """
    expected_labels = [str(p["label"]) for p in (panels_from_caption or [])]
    if len(expected_labels) <= 1:
        return {"rois": [], "pass3_status": "skipped_no_panels",
                "ocr_token_count": 0}

    try:
        from PIL import Image
        with Image.open(image_path) as img:
            image_size = img.size
    except Exception as e:
        logger.debug("Could not open %s for OCR: %s", image_path, e)
        return {"rois": [], "pass3_status": "image_open_failed",
                "ocr_token_count": 0}

    tokens = _ocr_figure_tokens(image_path)
    label_candidates = _extract_label_candidates(
        tokens,
        expected_labels=expected_labels,
        target_kind=target_kind,
    )
    # Drop candidates that don't match any expected label — OCR will
    # sometimes misread axis labels or internal annotations as single
    # capital letters, and we want to avoid emitting ROIs for those.
    label_candidates = [lc for lc in label_candidates
                        if lc["label"] in expected_labels]

    if not label_candidates:
        return {"rois": [], "pass3_status": "no_labels_found",
                "ocr_token_count": len(tokens)}

    rois = _approximate_panel_rois(
        image_size,
        label_candidates,
        expected_labels,
        target_kind=target_kind,
    )

    detected = {r["label"] for r in rois if r.get("roi_px")}
    status = ("completed" if set(expected_labels).issubset(detected)
              else "partial_ocr")
    return {"rois": rois, "pass3_status": status,
            "ocr_token_count": len(tokens),
            "image_size_px": list(image_size)}


# ---------------------------------------------------------------------------
# Pass 3c — compound figure resolution (file rename + sub-figure split)
# ---------------------------------------------------------------------------
#
# When Pass 3b marks a figure as ``*_compound`` it tells us the extracted
# image actually contains more than one logical figure (e.g. Pugh 2001's
# Fig 3 + Fig 4 landed in one docling Picture). Pass 3c takes those hints
# and does three small but visible things:
#
#   1. Partition the ROIs into per-sub-figure groups.
#   2. Match each "extra" group to a ``missing_figures[]`` entry so the
#      sub-figure picks up a real figure_number + caption.
#   3. Rename the PNG on disk to range notation (``fig_3-4.png``), record
#      the previous name, and emit a standalone figure record for each
#      recovered sub-figure.
#
# Inline in figures.json — the new records carry ``image_shared_with``
# pointing at the host figure_id so consumers know the PNG is shared.


def _numeric_key(num: str):
    """Sort key for figure numbers that may have trailing letters
    (``"9a"`` < ``"10"``). Non-numeric falls back to a large sentinel."""
    m = re.match(r"(\d+)([A-Za-z]*)$", str(num or "").strip())
    if not m:
        return (10**9, str(num))
    return (int(m.group(1)), m.group(2))


def _format_compound_filename(stem_prefix: str, numbers: List[str],
                              extension: str) -> str:
    """Compose a compound filename from a sorted list of figure numbers.

    ``stem_prefix`` is the pre-number part of the original filename
    (typically ``"fig_"`` or ``"plate_"``). Contiguous runs are joined
    with ``-`` (e.g., ``fig_3-4.png``), non-contiguous with ``+``
    (``fig_3+7.png``). Leading letter suffixes on any number fall back
    to ``+`` joining because ``3a-4`` is ambiguous.
    """
    if not numbers:
        return f"{stem_prefix}unknown{extension}"
    try:
        ints = [int(re.match(r"(\d+)", str(n)).group(1)) for n in numbers]
    except (AttributeError, ValueError):
        return f"{stem_prefix}{'+'.join(numbers)}{extension}"
    has_suffix = any(not str(n).isdigit() for n in numbers)
    contiguous = (not has_suffix and len(ints) >= 2
                  and all(b - a == 1 for a, b in zip(ints, ints[1:])))
    if contiguous:
        return f"{stem_prefix}{ints[0]}-{ints[-1]}{extension}"
    joiner = "+"
    return f"{stem_prefix}{joiner.join(str(n) for n in numbers)}{extension}"


def _split_rois_by_parent(rois: List[Dict]) -> Dict[int, List[Dict]]:
    """Group ROIs by ``parent_figure_index``. Missing index → group 0."""
    groups: Dict[int, List[Dict]] = {}
    for r in rois:
        idx = r.get("parent_figure_index")
        if idx is None:
            idx = 0
        try:
            idx = int(idx)
        except (TypeError, ValueError):
            idx = 0
        groups.setdefault(idx, []).append(r)
    return groups


def _spatial_split_rois(rois: List[Dict], expected_labels: List[str],
                       image_size_px: List[int]) -> Dict[int, List[Dict]]:
    """Fallback when vision returned every panel under the same
    ``parent_figure_index`` but the label set clearly contains duplicates.

    Heuristic: cluster panel ROIs by the midpoint of their whole-panel
    bbox on the axis with the larger spread (long axis), pick a split at
    the median, then assign the side whose labels best match
    ``expected_labels`` as group 0 and the other as group 1.

    Returns ``{}`` if no clean split is possible (caller treats this as
    "vision failed to split — leave the figure alone").
    """
    panels = [r for r in rois if r.get("type") == "panel" and r.get("roi_px")]
    if len(panels) < 2:
        return {}

    label_seq = [p.get("label", "") for p in panels]
    if len(set(label_seq)) == len(label_seq):
        # No duplicates: group 0 is the whole lot; nothing to split.
        return {0: list(rois)}

    # Compute centroids on each axis; pick the axis with greater span.
    xs = [0.5 * (p["roi_px"][0] + p["roi_px"][2]) for p in panels]
    ys = [0.5 * (p["roi_px"][1] + p["roi_px"][3]) for p in panels]
    if (max(xs) - min(xs)) >= (max(ys) - min(ys)):
        centroids = xs
    else:
        centroids = ys

    median = sorted(centroids)[len(centroids) // 2]
    side_a, side_b = [], []
    for c, p in zip(centroids, panels):
        (side_a if c < median else side_b).append(p)
    # Handle ties — push anything equal to median onto the smaller side.
    if not side_a or not side_b:
        return {}

    expected_set = set(expected_labels or [])

    def match_score(group):
        return len({g.get("label", "") for g in group} & expected_set)

    # Group 0 is the one whose labels best match the caption's expected
    # set — that's the figure we already have a caption for. The other
    # side becomes the embedded extra figure.
    if match_score(side_a) >= match_score(side_b):
        primary, extra = side_a, side_b
    else:
        primary, extra = side_b, side_a

    groups: Dict[int, List[Dict]] = {0: list(primary), 1: list(extra)}

    # Route embedded_figure rois to whichever side contains their
    # parent_figure_index anchor — otherwise stick them on group 0.
    for r in rois:
        if r.get("type") == "panel":
            continue
        groups[0].append(r)
    return groups


def _match_embedded_group_to_missing(
    detected_labels: List[str],
    missing_figures: List[Dict],
) -> Optional[int]:
    """Return the index into ``missing_figures`` whose caption-parsed
    panel set best matches ``detected_labels``. The best match must cover
    at least half of the detected labels and share at least one label, or
    ``None`` is returned.
    """
    if not missing_figures or not detected_labels:
        return None
    detected_set = set(l for l in detected_labels if l)
    best_idx, best_overlap = None, 0
    for i, miss in enumerate(missing_figures):
        panels = parse_panels_from_caption(miss.get("caption_text_candidate", ""))
        labels = {p["label"] for p in panels}
        overlap = len(detected_set & labels)
        if overlap > best_overlap:
            best_overlap, best_idx = overlap, i
    if best_idx is None:
        return None
    # Require the overlap to cover at least half of the detected labels.
    if best_overlap * 2 < len(detected_set):
        return None
    return best_idx


def resolve_compound_figures(figures_file: Path) -> Dict:
    """Pass 3c — post-process figures.json to split compound figures and
    rename their images to range notation.

    For each figure whose ``pass3_status`` ends in ``_compound``:

    * Partition its ``rois`` by ``parent_figure_index`` (or fall back to
      a spatial split when vision collapsed everything under index 0).
    * Try to match each non-primary group to a ``missing_figures[]``
      entry — that gives the sub-figure a real number + caption.
    * Rename the PNG on disk to compound range notation
      (``fig_3-4.png``), record the old name in ``previous_filenames``.
    * Emit a new figure record per recovered sub-figure with
      ``image_shared_with = <host_figure_id>``.

    Mutates ``figures.json`` in place. Returns a small summary dict for
    the caller to log.
    """
    if not figures_file.exists():
        return {"resolved": 0, "renamed": 0, "unchanged": 0}

    try:
        data = json.load(figures_file.open(encoding="utf-8"))
    except Exception as e:
        logger.warning("Pass 3c skipped: couldn't read %s: %s", figures_file, e)
        return {"resolved": 0, "renamed": 0, "unchanged": 0}

    figures = data.get("figures", []) or []
    missing_list = data.get("missing_figures", []) or []

    new_records: List[Dict] = []
    resolved_missing_indices: set = set()
    n_renamed = n_resolved = n_unchanged = 0

    # Iterate on a copy — we might add records, and we set fields in
    # place on the host figures.
    for host in list(figures):
        status = host.get("pass3_status") or ""
        if not status.endswith("_compound"):
            continue
        # Idempotent re-runs: skip figures this pass has already handled.
        prior = host.get("pass3c_status")
        if prior in ("resolved", "unsplit"):
            continue

        rois = host.get("rois") or []
        expected_labels = [p.get("label") for p in
                           (host.get("panels_from_caption") or [])
                           if p.get("label")]

        groups = _split_rois_by_parent(rois)
        # If vision dumped everything under one index but duplicates
        # exist, try a spatial split.
        if len(groups) <= 1:
            groups = _spatial_split_rois(
                rois, expected_labels,
                host.get("image_size_px") or [0, 0],
            )

        if len(groups) <= 1 or 0 not in groups:
            # Could not split — leave the figure alone but note it.
            n_unchanged += 1
            host["pass3c_status"] = "unsplit"
            continue

        # Primary group: figure 0's panels stay on the host record; its
        # label set should match the caption's expected set.
        host_rois = groups.pop(0)
        extra_groups = [groups[k] for k in sorted(groups.keys())]

        # Build a standalone figure record for each extra group.
        recovered_numbers: List[str] = []
        host_id = host.get("figure_id", "")
        for g_ord, extra_rois in enumerate(extra_groups, start=1):
            detected = [r.get("label") for r in extra_rois
                        if r.get("type") == "panel" and r.get("label")]
            miss_idx = _match_embedded_group_to_missing(
                detected,
                [m for i, m in enumerate(missing_list)
                 if i not in resolved_missing_indices],
            )
            # _match returned an index into the FILTERED list; map it
            # back to the original missing_list index.
            abs_miss_idx = None
            if miss_idx is not None:
                seen = -1
                for i, _m in enumerate(missing_list):
                    if i in resolved_missing_indices:
                        continue
                    seen += 1
                    if seen == miss_idx:
                        abs_miss_idx = i
                        break

            if abs_miss_idx is not None:
                miss = missing_list[abs_miss_idx]
                resolved_missing_indices.add(abs_miss_idx)
                emb_number = miss.get("figure_number")
                emb_caption = miss.get("caption_text_candidate") or ""
            else:
                emb_number = None
                emb_caption = ""

            caption_source = (
                "compound_split_from_missing_figures"
                if abs_miss_idx is not None and emb_caption else None
            )
            caption_candidate = []
            if emb_caption:
                evidence = _caption_candidate(
                    text=emb_caption,
                    page=None,
                    bbox=None,
                    source=caption_source,
                    picture_page=host.get("page"),
                    distance=None,
                    confidence="low",
                )
                evidence["chosen"] = True
                evidence.pop("_full_caption_text", None)
                caption_candidate = [evidence]

            rec = {
                "figure_id": f"{host_id}_embedded_{g_ord}",
                "figure_type": host.get("figure_type", "figure"),
                "figure_number": emb_number,
                "figure_number_source": (
                    "compound_split_from_missing_figures"
                    if abs_miss_idx is not None else None
                ),
                "caption_text": emb_caption,
                "caption_page": None,
                "caption_bbox": None,
                "caption_source": caption_source,
                "caption_kind": _caption_kind(emb_caption),
                "caption_status": "uncertain" if emb_caption else "unbound",
                "caption_confidence": "low" if emb_caption else None,
                "caption_page_distance": None,
                "caption_candidates": caption_candidate,
                "image_shared_with": host_id,
                "page": host.get("page"),
                "bbox": host.get("bbox"),
                "bbox_coord_system": host.get("bbox_coord_system"),
                "rois": extra_rois,
                "pass3_status": status.replace("_compound", ""),
                "pass3_backend": host.get("pass3_backend"),
                "pass3c_status": ("resolved" if abs_miss_idx is not None
                                  else "split_but_unmatched"),
                "panels_from_caption": parse_panels_from_caption(emb_caption),
            }
            if host.get("image_size_px"):
                rec["image_size_px"] = list(host["image_size_px"])
            if emb_number:
                recovered_numbers.append(str(emb_number))
            new_records.append(rec)
            if abs_miss_idx is not None:
                n_resolved += 1

        # Rewrite the host figure's rois to just its own group.
        host["rois"] = host_rois

        # Rename the PNG if we have at least one numbered sub-figure.
        if recovered_numbers:
            try:
                img_path = Path(host.get("file_path", ""))
                if img_path.exists():
                    all_numbers = [str(host.get("figure_number", ""))]
                    all_numbers.extend(recovered_numbers)
                    # Drop empty/None entries, stable-sort numerically.
                    all_numbers = [n for n in all_numbers if n]
                    all_numbers.sort(key=_numeric_key)
                    stem = img_path.stem
                    m = re.match(r"^([A-Za-z_]+)", stem)
                    prefix = (m.group(1) if m else "fig_")
                    if not prefix.endswith("_"):
                        prefix = prefix + "_"
                    new_name = _format_compound_filename(
                        prefix, all_numbers, img_path.suffix,
                    )
                    if new_name != img_path.name:
                        new_path = img_path.with_name(new_name)
                        # If a file already exists at the target name,
                        # leave as-is rather than clobbering it.
                        if not new_path.exists():
                            img_path.rename(new_path)
                            host.setdefault("previous_filenames",
                                            []).append(img_path.name)
                            host["filename"] = new_name
                            host["file_path"] = str(new_path)
                            # New records share the same image file.
                            for rec in new_records:
                                if rec.get("image_shared_with") == host_id:
                                    rec["filename"] = new_name
                                    rec["file_path"] = str(new_path)
                            n_renamed += 1
                        else:
                            logger.warning(
                                "Pass 3c: target %s already exists; not "
                                "renaming %s", new_path.name, img_path.name,
                            )
            except Exception as e:
                logger.warning("Pass 3c rename failed for %s: %s",
                               host.get("figure_id"), e)

        host["pass3c_status"] = "resolved"

    # Insert new records after their host so order stays predictable.
    if new_records:
        out: List[Dict] = []
        by_host: Dict[str, List[Dict]] = {}
        for rec in new_records:
            by_host.setdefault(rec.get("image_shared_with", ""), []).append(rec)
        for fig in figures:
            out.append(fig)
            fid = fig.get("figure_id", "")
            if fid in by_host:
                out.extend(by_host[fid])
        data["figures"] = out

    # Remove resolved missing_figures entries.
    if resolved_missing_indices:
        data["missing_figures"] = [
            m for i, m in enumerate(missing_list)
            if i not in resolved_missing_indices
        ]
        data["total_missing_figures"] = len(data["missing_figures"])

    # Count logical records, including records sharing a raster (#332).
    data["total_figures"] = len(data.get("figures") or [])
    with figures_file.open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)

    return {
        "resolved": n_resolved,
        "renamed": n_renamed,
        "unchanged": n_unchanged,
        "new_records": len(new_records),
    }


# ---------------------------------------------------------------------------
# Chunk ↔ figure cross-reference pass
# ---------------------------------------------------------------------------


def link_chunks_to_figures(
    chunks: List[Dict],
    figures: List[Dict],
) -> Tuple[List[Dict], List[Dict]]:
    """Post-chunking bidirectional link between body-text figure mentions
    and figure objects.

    Scans each chunk's text for "Fig. N" / "Figure N" / "Pl. N" / etc.
    mentions, looks up figures whose parsed figure number matches, and
    records the link in both directions:

    * ``chunks[i]["figure_refs"]`` — list of ``figure_id`` referenced in
      that chunk.
    * ``figures[j]["referenced_in_chunks"]`` — list of ``chunk_id`` that
      mention that figure.

    Multiple figures can share a figure_number in the same doc (e.g.,
    "Fig. 1A" vs "Fig. 1B" or plate reuse); in that case the link is
    local to a uniquely supported page when numbers span multiple pages.
    Unresolved page collisions are reported in ambiguous_figure_refs. Figures without a parseable
    number simply never match and come out with an empty
    ``referenced_in_chunks`` — accurate, and distinguishable from zero
    references to a parseable-number figure.

    Returns the mutated lists (they are also modified in place).
    """
    # These are derived links, not accumulated observations. Rebuild both
    # directions so rechunking/removing figures cannot leave dangling IDs.
    for chunk in chunks:
        chunk["figure_refs"] = []
    for figure in figures:
        figure["referenced_in_chunks"] = []
    by_number = {}
    by_id = {}
    for fig in figures:
        number = fig.get("figure_number") or parse_figure_number(fig.get("caption_text"))
        if number:
            by_number.setdefault(str(number), []).append(fig)
            by_id[fig["figure_id"]] = fig

    known = set(by_number)
    for chunk in chunks:
        chunk.pop("ambiguous_figure_refs", None)
        pages = {item["page"] for item in chunk.get("source_items") or []
                 if isinstance(item.get("page"), int)}
        linked = set()
        unresolved = {}
        for mention in _FIGURE_REF_RE.finditer(chunk.get("text") or ""):
            numbers = _reference_figure_numbers(
                mention.group(1), known, plural=bool(_PLURAL_FIGURE_REF_RE.match(mention.group())))
            for number in numbers:
                candidates = by_number.get(number, [])
                candidate_pages = {fig.get("page") for fig in candidates}
                if len(candidate_pages) > 1:
                    # Across chapters a repeated number alone cannot identify a
                    # target. Accept a unique local page (including facing-page
                    # captions); keep same-page panels and shared plates together.
                    nearby = {p for p in candidate_pages if p is not None
                              and any(abs(p - source) <= 1 for source in pages)}
                    if len(nearby) != 1 or None in candidate_pages:
                        unresolved[number] = len(candidates)
                        continue
                    candidates = [fig for fig in candidates if fig.get("page") in nearby]
                linked.update(fig["figure_id"] for fig in candidates)
        if unresolved:
            chunk["ambiguous_figure_refs"] = [
                {"figure_number": number, "candidate_count": count}
                for number, count in unresolved.items()]
        chunk["figure_refs"] = sorted(linked)
        if chunk.get("chunk_id"):
            for fid in linked:
                by_id[fid]["referenced_in_chunks"].append(chunk["chunk_id"])
    return chunks, figures


# ---------------------------------------------------------------------------
# HTML QC report
# ---------------------------------------------------------------------------


_REPORT_CSS = """
body { font-family: -apple-system, system-ui, sans-serif; margin: 2em; color: #222; }
header { border-bottom: 1px solid #ddd; padding-bottom: 0.5em; margin-bottom: 1em; }
h1 { margin: 0 0 0.2em; font-size: 1.4em; }
h2 { margin: 2em 0 0.5em; font-size: 1.1em; color: #555; border-bottom: 1px solid #eee; padding-bottom: 0.3em; }
.meta { color: #666; font-size: 0.9em; }
.fig { display: flex; gap: 1em; margin: 1.5em 0; padding: 0.5em; border: 1px solid #eee; border-radius: 4px; }
.fig img { max-width: 320px; max-height: 300px; object-fit: contain; border: 1px solid #eee; background: #fafafa; }
.fig .body { flex: 1; min-width: 0; }
.fig .id { font-family: ui-monospace, monospace; font-size: 0.85em; color: #888; }
.fig .caption { margin-top: 0.25em; white-space: pre-wrap; }
.fig .tag { display: inline-block; font-size: 0.75em; padding: 0.1em 0.5em; border-radius: 4px; margin-right: 0.3em; }
.tag.docling { background: #e0f0ff; color: #03538b; }
.tag.heuristic { background: #fff3d6; color: #8a5a00; }
.tag.bound { background: #e0ffe0; color: #035e03; }
.tag.uncertain { background: #fff3d6; color: #8a5a00; }
.tag.unbound { background: #ffe0e0; color: #8b0303; }
.tag.none { background: #ffe0e0; color: #8b0303; }
.tag.method { background: #eee; color: #555; }
.tag.type-figure { background: #e0ffe0; color: #035e03; }
.tag.type-plate  { background: #e8e0ff; color: #4a1f94; }
.tag.type-subpanel { background: #fff0d6; color: #6e4200; }
.tag.type-graphical_element { background: #eee; color: #555; }
.tag.type-unclassified { background: #ffe0e0; color: #8b0303; }
.refs { margin-top: 0.3em; color: #666; font-size: 0.85em; }
details > summary { cursor: pointer; color: #666; font-size: 0.95em; margin: 1em 0 0.5em; }
"""


# Ordered for rendering — real figures first, review bucket last.
_REPORT_SECTIONS = [
    ("Figures", {FIGURE_TYPE_FIGURE}),
    ("Plates", {FIGURE_TYPE_PLATE}),
    ("Subpanels", {FIGURE_TYPE_SUBPANEL}),
    ("Needs review (graphical elements / unclassified)",
     {FIGURE_TYPE_GRAPHICAL, FIGURE_TYPE_UNCLASSIFIED}),
]


def generate_figures_report(hash_dir: Path) -> Optional[Path]:
    """Write ``<hash_dir>/figures_report.html`` — a human-readable QC surface.

    Side-by-side thumbnails and captions for every figure, with source
    tags so it's easy to spot captions that came from the heuristic
    fallback (most likely to need manual review) and figures with no
    caption at all. Also shows which chunks reference each figure, when
    the cross-ref pass has run.

    Returns the path written, or None if figures.json was missing.
    """
    figures_file = hash_dir / "figures.json"
    if not figures_file.exists():
        return None
    try:
        figures_data = json.load(figures_file.open(encoding="utf-8"))
    except Exception as e:
        logger.warning("Could not read %s: %s", figures_file, e)
        return None

    figures = figures_data.get("figures", [])
    metadata = {}
    metadata_file = hash_dir / "metadata.json"
    if metadata_file.exists():
        try:
            metadata = json.load(metadata_file.open(encoding="utf-8"))
        except Exception:
            pass

    title = metadata.get("title") or metadata.get("filename") or hash_dir.name
    year = metadata.get("year")
    authors = ", ".join(
        f"{a.get('forename','').strip()} {a.get('surname','').strip()}".strip()
        for a in metadata.get("authors", []) or []
    )

    # Build HTML
    parts = [
        "<!doctype html>",
        "<html><head><meta charset='utf-8'>",
        f"<title>Figures — {html.escape(str(title))}</title>",
        f"<style>{_REPORT_CSS}</style>",
        "</head><body>",
        "<header>",
        f"<h1>{html.escape(str(title))}</h1>",
        f"<div class='meta'>{html.escape(authors)}"
        + (f" · {year}" if year else "")
        + f" · hash <code>{hash_dir.name}</code>"
        + f" · {len(figures)} figure(s)</div>",
        "</header>",
    ]

    # Group figures by type so real content comes first and the review
    # bucket (graphical elements + unclassified) can be collapsed.
    by_type: Dict[str, List[Dict]] = {}
    for fig in figures:
        by_type.setdefault(fig.get("figure_type") or FIGURE_TYPE_UNCLASSIFIED, []).append(fig)

    def _render_figure(fig: Dict) -> List[str]:
        img_rel = fig.get("filename") or ""
        img_path = f"figures/{img_rel}" if img_rel else ""
        src = fig.get("caption_source")
        source_label = {
            "docling_caption_link": "<span class='tag docling'>docling-linked</span>",
            "heuristic_proximity": "<span class='tag heuristic'>heuristic</span>",
            "plate_legend": "<span class='tag heuristic'>plate legend</span>",
            "plate_legend_reconciled": (
                "<span class='tag heuristic'>plate legend reconciled</span>"
            ),
            "facing_page_plate_legend": (
                "<span class='tag heuristic'>facing-page legend</span>"
            ),
            "plate_legend_sequence_reconciled": (
                "<span class='tag heuristic'>legend number reconciled</span>"
            ),
        }.get(src)
        src_tag = source_label or (
            "<span class='tag none'>no-caption</span>"
            if not fig.get("caption_text") else
            f"<span class='tag heuristic'>{html.escape(str(src or 'unknown source'))}</span>"
        )
        evidence = caption_evidence_summary(fig)
        status = evidence["caption_status"]
        evidence_tags = (
            f"<span class='tag {html.escape(str(status))}'>"
            f"{html.escape(str(status))}</span>"
        )
        if evidence["caption_confidence"]:
            evidence_tags += (
                f"<span class='tag method'>confidence: "
                f"{html.escape(str(evidence['caption_confidence']))}</span>"
            )
        if evidence["caption_kind"]:
            evidence_tags += (
                f"<span class='tag method'>"
                f"{html.escape(str(evidence['caption_kind']))}</span>"
            )
        if evidence["caption_page_distance"] not in (None, 0):
            evidence_tags += (
                f"<span class='tag method'>page distance: "
                f"{evidence['caption_page_distance']}</span>"
            )
        ftype = fig.get("figure_type") or FIGURE_TYPE_UNCLASSIFIED
        type_tag = f"<span class='tag type-{html.escape(ftype)}'>{html.escape(ftype)}</span>"

        fig_num = fig.get("figure_number") or ""
        page = fig.get("page")
        caption = fig.get("caption_text") or fig.get("caption") or ""
        refs = fig.get("referenced_in_chunks") or []

        out: List[str] = ["<div class='fig'>"]
        if img_path:
            out.append(f"<img src='{html.escape(img_path)}' alt='{html.escape(img_rel)}'>")
        else:
            out.append("<div style='width:320px;background:#fafafa;'></div>")
        out.append("<div class='body'>")
        # id line: figure_id · Fig. 3 · panel_b · page 5
        id_parts = [html.escape(fig.get("figure_id", ""))]
        if fig_num:
            id_parts.append(f"Fig. {html.escape(str(fig_num))}")
        if fig.get("panel_letter"):
            id_parts.append(f"panel {html.escape(fig['panel_letter'])}")
        if page is not None:
            id_parts.append(f"page {page}")
        out.append(f"<div class='id'>{' · '.join(id_parts)}</div>")
        out.append(f"<div>{type_tag}{src_tag}{evidence_tags}</div>")
        out.append(
            f"<div class='caption'>{html.escape(caption) if caption else '<em>(no caption)</em>'}</div>"
        )
        candidates = fig.get("caption_candidates") or []
        if candidates:
            out.append("<details><summary>caption evidence</summary><ol>")
            for candidate in candidates:
                decision = "chosen" if candidate.get("chosen") else "rejected"
                reason = candidate.get("rejection_reason")
                candidate_text = candidate.get("caption_text") or ""
                detail = ", ".join(str(value) for value in (
                    candidate.get("caption_source"),
                    candidate.get("confidence"),
                    f"page {candidate.get('caption_page')}",
                    f"distance {candidate.get('distance_pts')} pt",
                    reason,
                ) if value not in (None, ""))
                out.append(
                    f"<li><strong>{decision}</strong> "
                    f"({html.escape(detail)}): "
                    f"{html.escape(candidate_text)}</li>"
                )
            out.append("</ol></details>")
        if refs:
            out.append(
                "<div class='refs'>referenced in "
                + ", ".join(f"<code>{html.escape(c)}</code>" for c in refs)
                + "</div>"
            )
        out.append("</div></div>")
        return out

    for heading, type_set in _REPORT_SECTIONS:
        figs = [f for t in type_set for f in by_type.get(t, [])]
        if not figs:
            continue
        # The "Needs review" section starts collapsed — it's for humans
        # to skim quickly, not central to the report's primary content.
        is_review = "Needs review" in heading
        if is_review:
            parts.append(f"<details><summary><h2 style='display:inline'>{html.escape(heading)} "
                         f"({len(figs)})</h2></summary>")
        else:
            parts.append(f"<h2>{html.escape(heading)} ({len(figs)})</h2>")
        for fig in figs:
            parts.extend(_render_figure(fig))
        if is_review:
            parts.append("</details>")

    parts.append("</body></html>")
    out = hash_dir / "figures_report.html"
    out.write_text("\n".join(parts), encoding="utf-8")
    return out


# ---------------------------------------------------------------------------
# Lossless PNG size reduction (#184)
# ---------------------------------------------------------------------------
#
# Figures are 96.8% of the served bundle — 16.3 GB of a 19 GB production
# corpuscle — and on a 2,527-figure sample 47.6% of them are greyscale stored
# as RGB: a scanned line engraving whose three channels are bit-identical.
# Dropping the two redundant channels and re-encoding measured -33.2% across
# the whole figure set, with no quality decision to make.
#
# Two rules keep it lossless, and both are load-bearing:
#
#   * Smallest-of-N, with the original always a candidate. A blanket
#     `optimize=True` re-encode made 52.1% of sampled figures *larger* —
#     line art compresses worse under PIL's filter choices than under the
#     encoder that wrote it — so re-encoding unconditionally is a net loss.
#   * Verify the channel drop rather than trusting it. The re-encoded
#     candidate is decoded and compared against the source pixels before it
#     is allowed to replace anything; a mismatch keeps the original.
#
# Bitonal (<=2 grey levels) -> mode "1" is deliberately not attempted. It is
# only bit-exact when the two levels are 0 and 255, it covers 3.4% of figures,
# and it is a rounding error in the savings — not worth owning a lossy path.


def _encode_png(im) -> bytes:
    """PNG-encode ``im`` in memory with zlib optimization enabled."""
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    return buf.getvalue()


def _is_greyscale_rgb(im) -> bool:
    """True when an RGB image's three channels are bit-identical.

    Exact equality, not a tolerance — that is what makes the drop to mode
    "L" reversible. A figure carrying even a few genuinely coloured pixels
    (a coloured scale bar, a librarian's stamp, ringing from a JPEG source)
    is left alone, so this under-counts rather than over-counts.
    """
    from PIL import ImageChops

    r, g, b = im.split()
    if ImageChops.difference(r, g).getbbox() is not None:
        return False
    return ImageChops.difference(g, b).getbbox() is None


def _grey_roundtrips(source, data: bytes) -> bool:
    """True when ``data`` decodes to exactly ``source``'s grey content.

    ``source`` is RGB with R == G == B, so its red channel *is* the image.
    Comparing the decoded mode-"L" candidate against that channel is the
    exact invariant a consumer would observe.
    """
    from PIL import Image, ImageChops

    with Image.open(io.BytesIO(data)) as decoded:
        decoded.load()
        if decoded.mode != "L" or decoded.size != source.size:
            return False
        return ImageChops.difference(decoded, source.getchannel("R")).getbbox() is None


def shrink_figure_png(path) -> int:
    """Rewrite a just-saved figure PNG as its smallest lossless encoding.

    Returns bytes saved (0 if the original was already the smallest form).
    This is an optimization and never a correctness dependency, so every
    failure path leaves the file exactly as it was found.
    """
    from PIL import Image

    path = Path(path)
    try:
        original_size = path.stat().st_size
        with Image.open(path) as im:
            im.load()
            if im.mode not in ("RGB", "L"):
                # RGBA would silently lose alpha on a channel drop, and
                # palette images are already indexed. Neither occurs in
                # this corpus (2,513 RGB + 14 L across the sample), so
                # bail rather than carry an untested branch.
                return 0

            best: Optional[bytes] = None
            # Same-mode re-encode. No verification needed: PNG is lossless
            # and the pixels are untouched, so only the encoding changes.
            candidate = _encode_png(im)
            if len(candidate) < original_size:
                best = candidate

            if im.mode == "RGB" and _is_greyscale_rgb(im):
                candidate = _encode_png(im.convert("L"))
                target = len(best) if best is not None else original_size
                if len(candidate) < target:
                    if _grey_roundtrips(im, candidate):
                        best = candidate
                    else:
                        logger.warning(
                            "%s: greyscale re-encode did not round-trip; "
                            "keeping the original", path.name,
                        )

        if best is None:
            return 0
        # Replace atomically. stage1 tasks do hit their wall-clock limit on
        # this corpus, and a truncated figure would outlive the run.
        tmp = path.with_name(path.name + ".shrink.tmp")
        tmp.write_bytes(best)
        os.replace(tmp, path)
        return original_size - len(best)
    except Exception as e:
        logger.debug("PNG shrink skipped for %s: %s", path, e)
        return 0


def shrink_figures_dir(figures_dir) -> Tuple[int, int]:
    """Shrink every PNG in ``figures_dir``. Returns (files_changed, bytes_saved).

    Run once, after every producer has finished, rather than at each save
    site: in the default `native` mode the resolution pass re-renders and
    overwrites docling's output, so shrinking at write time would do the
    work twice and still miss figures that the resolution pass skips for
    want of a bbox.
    """
    figures_dir = Path(figures_dir)
    if not figures_dir.is_dir():
        return 0, 0
    changed = saved = 0
    for png in sorted(figures_dir.glob("*.png")):
        delta = shrink_figure_png(png)
        if delta > 0:
            changed += 1
            saved += delta
    return changed, saved


# ---------------------------------------------------------------------------
# Resolution-aware figure rendering (#121)
# ---------------------------------------------------------------------------
#
# Shared by the extraction stage (default `native` mode) and
# tools/backfill_figure_dpi.py. Renders a figure's page region from the source
# PDF at a chosen scale, so a figure's saved resolution can either track
# its native source density (scans, embedded images) or use a fixed
# scale. The render covers the bbox region (not the raw embedded image)
# so vector annotations + composite raster/vector + multi-panel plates
# survive at native fidelity.

_NATIVE_SKIP_METHODS = ("pymupdf",)  # already native (raw xref pixmap)


def figure_rect_for_bbox(bbox, coord_system: str, page_height: float):
    """Translate a stored figure bbox to a PyMuPDF (top-left origin) Rect.

    docling stores ``[l, b, r, t]`` bottom-left (``t > b``); the PyMuPDF
    fallback already stores top-left ``[x0, y0, x1, y1]``. Returns a
    ``fitz.Rect`` or ``None`` for an unknown coord system.
    """
    import fitz

    l, a, r, b = (float(v) for v in bbox)
    if coord_system == "pdf_pts_bottom_left":
        return fitz.Rect(l, page_height - b, r, page_height - a)
    if coord_system == "pdf_pts_top_left":
        return fitz.Rect(l, a, r, b)
    return None


def cap_scale_to_pixels(rect_w: float, rect_h: float, scale: float, cap):
    """Reduce ``scale`` so the rendered figure's longest side fits ``cap``.

    Returns ``(scale, capped)``. ``cap`` of ``None`` or a figure already
    inside it returns the scale unchanged.

    The bound is the cap within a pixel or two, not to the pixel:
    PyMuPDF sizes a pixmap from the integer rect of the transformed
    clip, which does not depend only on ``rect * scale``, so a figure
    capped to 3000 can come back 3001. Aiming half a pixel under the cap
    narrows that without pretending to eliminate it, and the difference
    is 0.03% of the figure — the saving this exists for is 45%.

    A *pixel* ceiling, not a DPI one, and the two are not
    interchangeable (#184). Measured on the 1,775-document reference
    tree, the byte-heavy figures are full plate pages at an ordinary
    400 dpi — 11-17 MB each, up to 16,237 px on a side — so a density cap
    does not reach them: capping 400 dpi to 300 leaves a 16,000 px figure
    at 12,000 px.

    3000 px is the default because it is free where it matters. Of 1,015
    figures with detected panels, 966 (95%) are already under it and the
    median one loses 0%; across all 21,521 figures it recovers 2.74 GiB of
    11.88 GiB (23%). A rule that instead capped only figures with no
    detected panels recovers 2.71 GiB — 0.03 GiB more — while depending on
    `rois == 0`, which on this tree means "detection never ran" for 95% of
    figures rather than "has no panels". So the flat cap, which depends on
    nothing.
    """
    if not cap:
        return scale, False
    longest = max(rect_w, rect_h) * scale
    if longest <= cap:
        return scale, False
    return scale * ((cap - 0.5) / longest), True


def native_render_scale(doc, page, rect, vector_dpi: float, max_dpi):
    """Per-figure render scale for native mode (#121). Returns
    ``(scale, dpi, mode)``.

    A figure overlapping embedded raster image(s) renders at the densest
    overlapping source's native pixel density (``px/pt``); ``fitz.Matrix
    (s, s)`` renders ``s`` px/pt so ``scale == density`` and ``dpi ==
    72*density``. A pure-vector figure (no overlap) has no native
    resolution → ``vector_dpi`` fallback. ``max_dpi`` optionally caps it.
    """
    best_density = 0.0  # px per pt
    for img in page.get_images(full=True):
        xref = img[0]
        try:
            rects = page.get_image_rects(xref)
        except Exception:
            continue
        for r in rects:
            inter = r & rect
            if inter.is_empty or inter.get_area() <= 1.0:
                continue
            try:
                info = doc.extract_image(xref)
            except Exception:
                continue
            w_px, h_px = info.get("width", 0), info.get("height", 0)
            if w_px <= 0 or h_px <= 0 or r.width <= 0 or r.height <= 0:
                continue
            best_density = max(best_density, w_px / r.width, h_px / r.height)

    if best_density > 0:
        scale, mode = best_density, "native"
    else:
        scale, mode = vector_dpi / 72.0, "vector_fallback"
    if max_dpi and scale > max_dpi / 72.0:
        scale, mode = max_dpi / 72.0, mode + "_capped"
    return scale, round(scale * 72), mode


def complete_embedded_raster_bounds(page, rect):
    """Recover a narrowly clipped image edge from independent PDF geometry.

    Layout detection can cut lettering that is part of an embedded raster
    (#329). Only a near-identical image placement is evidence to extend it:
    at least 95% mutual overlap, every edge within 5 PDF points, and no new
    text block captured. Whole-page scans, adjacent images and prose do not
    justify expanding an ordinary figure. Returns (rect, evidence | None).
    """
    import fitz

    candidates = []
    for image in page.get_image_info():
        image_rect = fitz.Rect(image["bbox"])
        intersection = rect & image_rect
        if (intersection.is_empty or image_rect.is_empty
                or intersection.get_area() / rect.get_area() < .95
                or intersection.get_area() / image_rect.get_area() < .95
                or any(abs(a - b) > 5 for a, b in zip(rect, image_rect))):
            continue
        expanded = (rect | image_rect) & fitz.Rect(0, 0, page.cropbox.width, page.cropbox.height)
        if expanded == rect:
            continue
        # Any prose newly captured vetoes this repair. Raster lettering and
        # scale bars remain part of the corroborating image, not text blocks.
        if any(
            block[6] == 0
            and (fitz.Rect(block[:4]) & expanded).get_area()
                > (fitz.Rect(block[:4]) & rect).get_area() + .01
            for block in page.get_text("blocks")
        ):
            continue
        candidates.append((expanded, list(image_rect)))
    if len(candidates) != 1:
        return rect, None
    expanded, image_bbox = candidates[0]
    return expanded, {"source": "embedded_image_extent",
                      "image_bbox_pdf_pts_top_left": image_bbox,
                      "detected_bbox_pdf_pts_top_left": list(rect)}


def render_figures(
    pdf_path: Path,
    figures: List[Dict],
    figures_dir: Path,
    *,
    native: bool,
    fixed_scale: float = 2.0,
    vector_dpi: float = 300.0,
    max_dpi=None,
    pixel_cap=None,
    dry_run: bool = False,
    label_prefix: str = "",
    repair_bounds_only: bool = False,
) -> Dict[str, int]:
    """Render each figure record's PNG from its bbox + ``pdf_path`` (#121).

    ``native=True`` renders every docling-path figure at its source's
    native DPI (vector fallback ``vector_dpi``); ``native=False`` uses
    ``fixed_scale`` (DPI = 72*scale). Figures from the PyMuPDF fallback
    are skipped (already native via raw xref). Mutates each rendered
    ``fig`` with ``width``/``height``/``images_scale``/``render_dpi``/
    ``resolution_mode``. Returns counts.

    Near-identical embedded-raster boundaries can extend a clipped edge;
    ``repair_bounds_only`` re-renders just those repairs (for fixed mode).

    ``pixel_cap`` bounds each saved figure's longest side in pixels
    (#184) — see :func:`cap_scale_to_pixels` for why that is a different
    control from ``max_dpi`` and not substitutable by it.
    """
    import fitz

    stats = {"rendered": 0, "skipped_no_bbox": 0, "skipped_method": 0, "errors": 0}
    if repair_bounds_only:
        stats["skipped_unchanged"] = 0
    if not Path(pdf_path).is_file():
        stats["skipped_no_bbox"] = len(figures)
        return stats

    doc = fitz.open(str(pdf_path))
    try:
        for fig in figures:
            if fig.get("extraction_method") in _NATIVE_SKIP_METHODS:
                stats["skipped_method"] += 1
                continue
            bbox = fig.get("bbox")
            coord = fig.get("bbox_coord_system")
            page = fig.get("page")
            fname = fig.get("filename")
            if not bbox or not coord or not page or not fname:
                stats["skipped_no_bbox"] += 1
                continue
            page_idx = int(page) - 1
            if page_idx < 0 or page_idx >= doc.page_count:
                stats["skipped_no_bbox"] += 1
                continue
            pg = doc[page_idx]
            # Stored extraction coordinates are on the unrotated page.
            rect = figure_rect_for_bbox(bbox, coord, pg.cropbox.height)
            if rect is None or rect.is_empty or rect.width <= 0 or rect.height <= 0:
                stats["skipped_no_bbox"] += 1
                continue

            rect, boundary_evidence = complete_embedded_raster_bounds(pg, rect)
            if repair_bounds_only and boundary_evidence is None:
                stats["skipped_unchanged"] += 1
                continue

            if native:
                scale, dpi, mode = native_render_scale(doc, pg, rect, vector_dpi, max_dpi)
            else:
                scale, dpi, mode = fixed_scale, round(fixed_scale * 72), "fixed"
            scale, was_capped = cap_scale_to_pixels(
                rect.width, rect.height, scale, pixel_cap)
            if was_capped:
                dpi = round(scale * 72)
                mode = f"{mode}+pixel_capped"

            if dry_run:
                logger.info("[dry-run] %s%s → %d×%d px (%d dpi, %s)",
                            label_prefix, fname,
                            round(rect.width * scale), round(rect.height * scale),
                            dpi, mode)
                stats["rendered"] += 1
                continue
            try:
                render_rect = rect * pg.rotation_matrix
                pix = pg.get_pixmap(matrix=fitz.Matrix(scale, scale), clip=render_rect)
                out_path = figures_dir / fname
                out_path.parent.mkdir(parents=True, exist_ok=True)
                pix.save(str(out_path))
                if boundary_evidence is not None:
                    fig.setdefault("detected_bbox", list(bbox))
                    fig["bbox_boundary_evidence"] = boundary_evidence
                    fig["bbox"] = (
                        [rect.x0, pg.cropbox.height - rect.y1,
                         rect.x1, pg.cropbox.height - rect.y0]
                        if coord == "pdf_pts_bottom_left" else list(rect)
                    )
                previous_size = fig.get("image_size_px") or [fig.get("width"), fig.get("height")]
                if fig.get("rois") and (
                    boundary_evidence is not None or previous_size != [pix.width, pix.height]
                ):
                    # Re-rendering an existing build must never leave pixel
                    # boxes in the old raster frame (#305/#329). The caption
                    # inventory survives; a new panel pass must locate it.
                    fig["rois"] = []
                    fig["pass3_status"] = "stale_image_geometry"
                    fig["roi_geometry_invalidated"] = {
                        "reason": "raster_bounds_or_size_changed",
                        "previous_image_size_px": previous_size,
                    }
                    fig.pop("plate_number_discovery", None)
                fig["image_size_px"] = [pix.width, pix.height]
                fig["width"], fig["height"] = pix.width, pix.height
                fig["images_scale"] = round(scale, 4)
                fig["render_dpi"] = dpi
                fig["resolution_mode"] = mode
                stats["rendered"] += 1
            except Exception as e:
                logger.warning("%s%s: render failed: %s", label_prefix, fname, e)
                stats["errors"] += 1
    finally:
        doc.close()
    return stats
