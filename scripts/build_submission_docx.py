#!/usr/bin/env python3

import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "manuscript" / "submission-manuscript.md"
OUTPUT = ROOT / "manuscript" / "submission-manuscript-with-figures.docx"
SVG = ROOT / "figures" / "study-flow" / "figure0-study-flow.svg"
SVG_PNG = ROOT / "results" / "delivery" / "figure1-study-flow-docx.png"


def runs_from_markdown(paragraph, text):
    parts = re.split(r"(\*[^*]+\*|`[^`]+`)", text)
    for part in parts:
        if not part:
            continue
        if part.startswith("*") and part.endswith("*"):
            run = paragraph.add_run(part[1:-1])
            run.italic = True
        elif part.startswith("`") and part.endswith("`"):
            run = paragraph.add_run(part[1:-1])
            run.font.name = "Courier New"
        else:
            paragraph.add_run(part)


def set_cell_shading(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)


def parse_table(lines):
    rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in lines]
    return [rows[0]] + rows[2:]


def add_table(document, lines):
    rows = parse_table(lines)
    table = document.add_table(rows=len(rows), cols=len(rows[0]))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            cell = table.cell(i, j)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p = cell.paragraphs[0]
            runs_from_markdown(p, value)
            for run in p.runs:
                run.font.size = Pt(8.5)
                if i == 0:
                    run.bold = True
            if i == 0:
                set_cell_shading(cell, "DCE6F1")
    document.add_paragraph()


def configure(document):
    section = document.sections[0]
    section.top_margin = Inches(0.75)
    section.bottom_margin = Inches(0.75)
    section.left_margin = Inches(0.8)
    section.right_margin = Inches(0.8)
    styles = document.styles
    styles["Normal"].font.name = "Arial"
    styles["Normal"].font.size = Pt(10)
    for name, size in [("Title", 16), ("Heading 1", 14), ("Heading 2", 12), ("Heading 3", 10.5)]:
        styles[name].font.name = "Arial"
        styles[name].font.size = Pt(size)


def main():
    text = SOURCE.read_text(encoding="utf-8")
    if not SVG_PNG.exists():
        raise RuntimeError("Missing rendered study-flow PNG; run Rscript scripts/render_study_flow_png.R")
    image_map = {
        "../figures/study-flow/figure0-study-flow.svg": SVG_PNG,
        "../figures/endothelial-purity-gate-sensitivity/endothelial-purity-gate-sensitivity.png": ROOT / "figures" / "endothelial-purity-gate-sensitivity" / "endothelial-purity-gate-sensitivity.png",
        "../figures/donor-dominance-annotation-revision/donor-dominance-annotation-revision.png": ROOT / "figures" / "donor-dominance-annotation-revision" / "donor-dominance-annotation-revision.png",
        "../figures/GSE210248-independent-PAH/GSE210248-independent-PAH-replication.png": ROOT / "figures" / "GSE210248-independent-PAH" / "GSE210248-independent-PAH-replication.png",
        "../figures/GSE228643-cross-etiology/GSE228643-PH-PF-cross-etiology.png": ROOT / "figures" / "GSE228643-cross-etiology" / "GSE228643-PH-PF-cross-etiology.png",
        "../figures/GSE155512-arterial-controls/GSE155512-arterial-projection-controls.png": ROOT / "figures" / "GSE155512-arterial-controls" / "GSE155512-arterial-projection-controls.png",
        "../figures/module-reliability-benchmark/figure2-module-reliability.png": ROOT / "figures" / "module-reliability-benchmark" / "figure2-module-reliability.png",
        "../figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.png": ROOT / "figures" / "unsupervised-model-benchmark" / "figure3-unsupervised-model-benchmark.png",
        "../figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.png": ROOT / "figures" / "independent-diagnostic-figures" / "scoring-methods-and-donor-bootstrap.png",
        "../figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.png": ROOT / "figures" / "independent-diagnostic-figures" / "gene-jackknife-and-shared-gene-deletion.png",
        "../figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.png": ROOT / "figures" / "independent-diagnostic-figures" / "model-selection-random-subspaces-and-reconstruction.png",
    }

    document = Document()
    configure(document)
    lines = text.splitlines()
    i = 0
    first_heading = True
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            title = line[2:]
            if first_heading:
                p = document.add_paragraph(style="Title")
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.add_run(title)
                first_heading = False
            else:
                document.add_page_break()
                document.add_heading(title, level=1)
        elif line.startswith("## "):
            document.add_heading(line[3:], level=2)
        elif line.startswith("### "):
            document.add_heading(line[4:], level=3)
        elif line.startswith("!["):
            match = re.match(r"!\[(.*?)\]\((.*?)\)", line)
            if not match or match.group(2) not in image_map:
                raise RuntimeError(f"Unmapped image line: {line}")
            p = document.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.add_run().add_picture(str(image_map[match.group(2)]), width=Inches(6.75))
        elif line.startswith("|"):
            table_lines = []
            while i < len(lines) and lines[i].startswith("|"):
                table_lines.append(lines[i])
                i += 1
            add_table(document, table_lines)
            continue
        elif re.match(r"^\d+\. ", line):
            p = document.add_paragraph(style="List Number")
            runs_from_markdown(p, re.sub(r"^\d+\. ", "", line))
        elif line.startswith("- "):
            p = document.add_paragraph(style="List Bullet")
            runs_from_markdown(p, line[2:])
        else:
            p = document.add_paragraph()
            runs_from_markdown(p, line)
        i += 1

    document.save(OUTPUT)
    print(f"Wrote {OUTPUT.relative_to(ROOT)}: {OUTPUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
