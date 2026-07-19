#!/usr/bin/env python3
"""Mechanically derive the appendix index from the canonical registry.

The prose in the article is authored and checked separately.  This script only
prevents an R-identifier from being lost when the registry changes.
"""

from __future__ import annotations

import pathlib
import re


ROOT = pathlib.Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "registry.md"
OUTPUT = pathlib.Path(__file__).resolve().parent / "result_ledger.tex"
SYNOPSIS = pathlib.Path(__file__).resolve().parent / "result_synopsis.tex"


def tex(s: str) -> str:
    s = s.replace("`", "")
    s = s.replace("—", "--").replace("–", "--")
    s = s.replace("→", " to ").replace("∞", "infinity")
    s = s.replace("≤", " <= ").replace("≥", " >= ")
    s = s.replace("×", " x ").replace("⊗", " tensor ")
    repl = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    s = "".join(repl.get(c, c) for c in s)
    # pdfLaTeX is used deliberately; discard only residual ornamental
    # Unicode that has no mathematical content after the substitutions above.
    return s.encode("ascii", "ignore").decode("ascii")


def classify(title: str, body: str) -> str:
    t = (title + " " + body[:600]).lower()
    if "audit" in t or "no-go" in t or "obstruction" in t or "barrier" in t:
        return "audit / boundary"
    if "countermodel" in t or "stress" in t or "adversar" in t:
        return "stress theorem"
    if "reduction" in t or "normal form" in t:
        return "reduction"
    return "proved lemma family"


text = REGISTRY.read_text(encoding="utf-8")
matches = list(re.finditer(r"^### (R-\d{3})\s+(?:--?|—|–)\s*(.+)$", text, re.M))
entries: dict[str, tuple[str, str]] = {}
for i, m in enumerate(matches):
    rid, title = m.group(1), m.group(2).strip()
    end = matches[i + 1].start() if i + 1 < len(matches) else len(text)
    body = text[m.end():end]
    # Later registered entries supersede earlier summaries with the same id.
    entries[rid] = (title, body)

# A proof note can be completed a few minutes before the concurrent registry
# writer commits its summary.  Include such numbered notes in the snapshot so
# the article remains complete at build time.
for note in ROOT.glob("*_r[0-9][0-9][0-9].md"):
    first = note.read_text(encoding="utf-8")
    m = re.search(r"^# (R-\d{3})\s+(?:--?|—|–)\s*(.+)$", first, re.M)
    if m and m.group(1) not in entries:
        entries[m.group(1)] = (m.group(2).strip(), first[m.end():])

ordered = sorted(entries.items(), key=lambda x: int(x[0][2:]))

lines = [
    r"\begin{longtable}{@{}p{0.10\textwidth}p{0.16\textwidth}p{0.66\textwidth}@{}}",
    r"\toprule",
    r"Identifier & Kind & Registered result family \\",
    r"\midrule",
    r"\endfirsthead",
    r"\toprule",
    r"Identifier & Kind & Registered result family (continued) \\",
    r"\midrule",
    r"\endhead",
    r"\midrule",
    r"\multicolumn{3}{r}{Continued on the next page} \\",
    r"\endfoot",
    r"\bottomrule",
    r"\endlastfoot",
]
for rid, (title, body) in ordered:
    kind = classify(title, body)
    lines.append(f"\\R{{{rid[2:]}}} & {tex(kind)} & {tex(title)} \\\\")
lines.append(r"\end{longtable}")
lines.append("")
OUTPUT.write_text("\n".join(lines), encoding="utf-8")


def bullet_blocks(body: str) -> list[str]:
    """Return the theorem-bearing bullet blocks from one registry entry."""
    chunks = re.split(r"(?m)^(?=- )", body)
    keys = (
        "strongest", "exact", "theorem", "lemma", "reduction",
        "positive", "full-escape", "unique invariant", "spectral",
        "entropy", "operator ledger", "origin-sensitive",
    )
    chosen: list[str] = []
    for chunk in chunks:
        low = chunk[:180].lower()
        if chunk.startswith("- ") and any(k in low for k in keys):
            chosen.append(chunk)
    if not chosen:
        chosen = [c for c in chunks if c.startswith("- ")][:1]
    # Three theorem-bearing blocks are enough to identify the registered
    # mathematical payload while the full proof remains in the named note.
    return chosen[:3]


syn = [
    r"\begingroup",
    r"\setlength{\parindent}{0pt}",
    r"\setlength{\parskip}{0.35em}",
    r"\sloppy",
]
for rid, (title, body) in ordered:
    blocks = bullet_blocks(body)
    raw = "\n".join(blocks)
    raw = raw.replace("```text", "").replace("```", "")
    raw = re.sub(r"(?m)^-\s*", "", raw)
    raw = raw.replace("**", "")
    raw = re.sub(r"\s+", " ", raw).strip()
    if len(raw) > 2800:
        raw = raw[:2800].rsplit(" ", 1)[0] + "."
    syn.append(
        f"\\paragraph{{\\R{{{rid[2:]}}}: {tex(title)}.}} "
        f"\\emph{{{tex(classify(title, body))}.}} {tex(raw)}"
    )
syn.extend([r"\fussy", r"\endgroup", ""])
SYNOPSIS.write_text("\n\n".join(syn), encoding="utf-8")

print(
    f"wrote {OUTPUT} and {SYNOPSIS} with {len(ordered)} unique identifiers"
)
