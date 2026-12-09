#!/usr/bin/env python3

import json
import re
from pathlib import Path
from zipfile import ZipFile

from docx import Document

ROOT = Path(__file__).resolve().parents[1]
MD = ROOT / "manuscript" / "submission-manuscript.md"
DOCX = ROOT / "manuscript" / "submission-manuscript-with-figures.docx"

text = MD.read_text(encoding="utf-8")
ref_pos = text.index("# References")
fig_pos = text.index("# Figures")
table_pos = text.index("# Tables")
article = text[:ref_pos]

checks = []
for i in range(1, 9):
    checks.append((f"Figure {i} cited in article", bool(re.search(rf"Figure {i}(?![0-9])", article))))
    checks.append((f"Figure {i} caption", f"**Figure {i}." in text[fig_pos:table_pos]))
for i in range(1, 4):
    cited = bool(re.search(rf"Supplementary Figure(?:s)? [^.;)]*\b{i}\b", article))
    checks.append((f"Supplementary Figure {i} cited in article", cited))
    checks.append((f"Supplementary Figure {i} caption", f"**Supplementary Figure {i}." in text[fig_pos:table_pos]))
for i in range(1, 5):
    checks.append((f"Table {i} cited in article", bool(re.search(rf"Table {i}(?![0-9])", article))))
    checks.append((f"Table {i} title", f"## Table {i}." in text[table_pos:]))

checks.extend([
    ("figures after references", fig_pos > ref_pos),
    ("tables after figures", table_pos > fig_pos),
    ("eight embedded main figures", len(re.findall(r"^!\[Figure ", text, re.M)) == 8),
    ("three embedded supplementary figures", len(re.findall(r"^!\[Supplementary Figure ", text, re.M)) == 3),
    ("no internal checkpoint language", "checkpoint" not in article.lower()),
    ("no internal artifact manifest language", "artifact manifest" not in article.lower()),
    ("no rejected/rescue framing", "rejected" not in article.lower() and "rescue failed" not in article.lower()),
    ("public repository placeholder disclosed", "Repository and DOI details will be inserted before submission." in article),
    ("PH-PF terminology", "PH-PF" in article and "PHPF" not in article),
    ("50 references", text.count("doi:") == 50),
])

if not DOCX.exists():
    checks.append(("DOCX exists", False))
else:
    document = Document(DOCX)
    with ZipFile(DOCX) as archive:
        media = [name for name in archive.namelist() if name.startswith("word/media/")]
    headings = [p.text for p in document.paragraphs if p.style.name.startswith("Heading")]
    checks.extend([
        ("DOCX has four tables", len(document.tables) == 4),
        ("DOCX has eleven images", len(media) == 11),
        ("DOCX Figures section", headings.count("Figures") == 1),
        ("DOCX Supplementary Figures section", headings.count("Supplementary Figures") == 1),
        ("DOCX Tables section", headings.count("Tables") == 1),
    ])

failed = [name for name, passed in checks if not passed]
report = {
    "status": "passed" if not failed else "failed",
    "checks": [{"name": name, "passed": passed} for name, passed in checks],
    "failures": failed,
}
out = ROOT / "results" / "delivery" / "submission-manuscript-validation.json"
out.write_text(json.dumps(report, indent=2), encoding="utf-8")
print(json.dumps(report, indent=2))
raise SystemExit(1 if failed else 0)
