#!/usr/bin/env python3

import csv
import hashlib
import shutil
import zipfile
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt
import xlsxwriter

ROOT = Path(__file__).resolve().parents[1]
PKG_ROOT = ROOT / "submission-package"
PACKAGE = PKG_ROOT / "endothelial-mitochondrial-atlas-submission"
ZIP_PATH = PKG_ROOT / "endothelial-mitochondrial-atlas-submission.zip"

MAIN_FIGURES = [
    (1, ROOT / "figures/study-flow/figure0-study-flow.svg", "study design diagram"),
    (2, ROOT / "figures/endothelial-purity-gate-sensitivity/endothelial-purity-gate-sensitivity.pdf", "data-derived result figure"),
    (3, ROOT / "figures/donor-dominance-annotation-revision/donor-dominance-annotation-revision.pdf", "data-derived result figure; embeds fixed-seed UMAP assets"),
    (4, ROOT / "figures/GSE210248-independent-PAH/GSE210248-independent-PAH-replication.pdf", "data-derived result figure"),
    (5, ROOT / "figures/GSE228643-cross-etiology/GSE228643-PH-PF-cross-etiology.pdf", "data-derived result figure"),
    (6, ROOT / "figures/GSE155512-arterial-controls/GSE155512-arterial-projection-controls.pdf", "data-derived result figure"),
    (7, ROOT / "figures/module-reliability-benchmark/figure2-module-reliability.pdf", "data-derived result figure"),
    (8, ROOT / "figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.pdf", "data-derived result figure"),
]
SUPP_FIGURES = [
    (1, ROOT / "figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.pdf"),
    (2, ROOT / "figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.pdf"),
    (3, ROOT / "figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.pdf"),
]
SOURCE_DIRS = [
    ROOT / "results/endothelial-purity-gate-sensitivity-figure",
    ROOT / "results/donor-dominance-annotation-revision-figure",
    ROOT / "results/submission-figure-source-data",
    ROOT / "results/module-reliability-benchmark",
    ROOT / "results/unsupervised-model-benchmark",
    ROOT / "results/independent-diagnostic-figures",
]


def clean():
    if PACKAGE.exists():
        shutil.rmtree(PACKAGE)
    PACKAGE.mkdir(parents=True)
    ZIP_PATH.unlink(missing_ok=True)


def copy(src, dst):
    if not src.is_file() or src.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty required file: {src}")
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def add_heading(doc, text, level=1):
    p = doc.add_heading(text, level=level)
    p.style.font.name = "Arial"
    return p


def make_title_page():
    (PACKAGE / "01-title-page").mkdir(parents=True, exist_ok=True)
    doc = Document()
    styles = doc.styles
    styles["Normal"].font.name = "Arial"
    styles["Normal"].font.size = Pt(10)
    title = doc.add_paragraph()
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = title.add_run("Limited portability of endothelial mitochondrial transcriptomic states across human vascular single-cell cohorts")
    r.bold = True; r.font.size = Pt(16)
    for label in [
        "Authors: [AUTHOR NAMES REQUIRED]",
        "Affiliations: [AFFILIATIONS REQUIRED]",
        "Corresponding author: [NAME, ADDRESS AND EMAIL REQUIRED]",
        "ORCID identifiers: [REQUIRED WHERE APPLICABLE]",
        "Running title: Endothelial mitochondrial state portability",
    ]:
        p = doc.add_paragraph(label)
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_heading(doc, "Author contributions", 1)
    doc.add_paragraph("[CRediT roles require confirmation from all authors before submission.] Include Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Software, Supervision, Validation, Visualization, Writing - original draft, and Writing - review and editing as applicable.")
    add_heading(doc, "Funding", 1)
    doc.add_paragraph("This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.")
    add_heading(doc, "Competing interests", 1)
    doc.add_paragraph("The authors declare no competing interests.")
    add_heading(doc, "Acknowledgements", 1)
    doc.add_paragraph("[Confirm whether acknowledgements are required. Remove this placeholder if none.]")
    add_heading(doc, "Ethics", 1)
    doc.add_paragraph("This secondary analysis used publicly available, de-identified datasets and involved no new participant recruitment, contact or intervention. Ethics approvals and informed-consent procedures for the original studies are described in the cited source publications.")
    doc.save(PACKAGE / "01-title-page" / "title-page-REQUIRES-AUTHOR-INPUT.docx")


def make_cover_letter():
    (PACKAGE / "02-cover-letter").mkdir(parents=True, exist_ok=True)
    doc = Document()
    doc.styles["Normal"].font.name = "Arial"
    doc.styles["Normal"].font.size = Pt(10)
    doc.add_paragraph("[DATE]")
    doc.add_paragraph("Dear [EDITOR NAME],")
    doc.add_paragraph("Please consider our manuscript, \"Limited portability of endothelial mitochondrial transcriptomic states across human vascular single-cell cohorts,\" for publication as a [ARTICLE TYPE] in [JOURNAL].")
    doc.add_paragraph("This donor-aware benchmark tests whether curated endothelial mitochondrial transcriptomic modules transport across independent human vascular single-cell cohorts when donor structure, endothelial definition, external replication and matched negative controls are handled prospectively. Independent PAH replication showed limited direction concordance, and nominal arterial projection did not exceed expression-matched random modules. In contrast, PCA reconstructed complete module profiles in unseen cohorts better than matched-rank random subspaces. These results separate internal precision, covariance reconstruction and disease-effect portability, and provide a practical validation framework for public single-cell studies.")
    doc.add_paragraph("The work uses public de-identified datasets, includes no new participant recruitment, and is not under consideration elsewhere [AUTHOR CONFIRMATION REQUIRED]. All authors have approved the manuscript and agree with its submission [AUTHOR CONFIRMATION REQUIRED]. The authors declare no competing interests and report no specific funding.")
    doc.add_paragraph("The manuscript includes eight main figures, three supplementary figures, four tables and panel-level source data. Analysis code and archived repository details will be supplied before submission.")
    doc.add_paragraph("Sincerely,\n[CORRESPONDING AUTHOR]\n[INSTITUTION]\n[EMAIL]")
    doc.save(PACKAGE / "02-cover-letter" / "cover-letter-template-REQUIRES-AUTHOR-INPUT.docx")


def make_source_workbook():
    out = PACKAGE / "05-source-data" / "figure-source-data.xlsx"
    out.parent.mkdir(parents=True, exist_ok=True)
    workbook = xlsxwriter.Workbook(out)
    header = workbook.add_format({"bold": True, "bg_color": "#DCE6F1", "border": 1})
    readme = workbook.add_worksheet("README")
    rows = [
        ["Scope", "Panel-level source data for Figures 2-8 and Supplementary Figures 1-3."],
        ["Figure 1", "Study-design diagram; no underlying quantitative panel table."],
        ["Provenance", "All worksheets are copied from validated project CSV outputs without re-estimation."],
        ["Boundary", "Gene-withdrawal analyses are model sensitivity analyses, not experimental knockouts."],
    ]
    for r, row in enumerate(rows):
        readme.write_row(r, 0, row, header if r == 0 else None)
    readme.set_column(0, 0, 18); readme.set_column(1, 1, 100)
    used = {"README"}
    index_rows = []
    csvs = []
    for d in SOURCE_DIRS:
        csvs.extend(sorted(d.rglob("*.csv")))
    for n, src in enumerate(csvs, 1):
        rel = src.relative_to(ROOT).as_posix()
        base = src.stem[:22]
        sheet = f"D{n:02d}-{base}"[:31]
        while sheet in used:
            sheet = f"D{n:02d}-{base[:19]}x"[:31]
        used.add(sheet)
        ws = workbook.add_worksheet(sheet)
        with src.open(encoding="utf-8-sig", newline="") as f:
            data = list(csv.reader(f))
        for r, row in enumerate(data):
            ws.write_row(r, 0, row, header if r == 0 else None)
        if data:
            ws.autofilter(0, 0, max(0, len(data)-1), max(0, len(data[0])-1))
            ws.freeze_panes(1, 0)
        ws.set_column(0, max(0, len(data[0])-1 if data else 0), 18)
        index_rows.append([sheet, rel, max(0, len(data)-1)])
    index = workbook.add_worksheet("INDEX")
    index.write_row(0, 0, ["Worksheet", "Project source CSV", "Data rows"], header)
    for r, row in enumerate(index_rows, 1): index.write_row(r, 0, row)
    index.set_column(0, 0, 31); index.set_column(1, 1, 100); index.set_column(2, 2, 12)
    workbook.close()


def make_readme():
    text = """# Submission package

This is a journal-neutral biomedical manuscript package generated from validated project outputs.

## Contents

- `01-title-page`: editable title page with clearly marked author-input fields.
- `02-cover-letter`: editable journal-neutral cover-letter template.
- `03-manuscript`: polished Word manuscript and Markdown archival copy.
- `04-figures`: eight main figures and three supplementary figures in vector PDF or SVG.
- `05-source-data`: one Excel workbook with panel-level source data and the original validated CSV hierarchy.
- `06-reporting`: reporting checklist and reproducibility guides.
- `07-validation`: machine-readable validation reports and SHA256 checksums.

## Submission-critical author input

Before uploading to a journal, replace all bracketed placeholders in the title page and cover letter; confirm author order, affiliations, ORCID identifiers, CRediT contributions, corresponding-author details, acknowledgements, originality and author-approval declarations; select a target journal and article type; and replace the repository/DOI placeholder in the manuscript after code deposition.

## Figure provenance

Figure 1 is a deterministic study-design diagram. Figures 2-8 and Supplementary Figures 1-3 are generated from frozen project results and validated panel-level source data. No missing values were invented or inferred for figure construction.
"""
    (PACKAGE / "README.md").write_text(text, encoding="utf-8")


def make_manifest():
    rows = []
    for p in sorted(PACKAGE.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            rows.append((digest, p.relative_to(PACKAGE).as_posix(), p.stat().st_size))
    with (PACKAGE / "SHA256SUMS.txt").open("w", encoding="utf-8") as f:
        for digest, rel, _ in rows: f.write(f"{digest}  {rel}\n")
    with (PACKAGE / "package-manifest.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f); w.writerow(["relative_path", "size_bytes", "sha256"])
        for digest, rel, size in rows: w.writerow([rel, size, digest])


def zip_package():
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(PACKAGE.rglob("*")):
            if p.is_file(): z.write(p, p.relative_to(PKG_ROOT))


def main():
    clean()
    copy(ROOT / "manuscript/submission-manuscript-with-figures.docx", PACKAGE / "03-manuscript/main-manuscript-with-figures.docx")
    copy(ROOT / "manuscript/submission-manuscript.md", PACKAGE / "03-manuscript/main-manuscript.md")
    make_title_page(); make_cover_letter()
    for n, src, provenance in MAIN_FIGURES:
        ext = src.suffix.lower()
        copy(src, PACKAGE / "04-figures/main" / f"Figure-{n}{ext}")
    for n, src in SUPP_FIGURES:
        copy(src, PACKAGE / "04-figures/supplementary" / f"Supplementary-Figure-{n}.pdf")
    for src_dir in SOURCE_DIRS:
        for src in src_dir.rglob("*.csv"):
            copy(src, PACKAGE / "05-source-data/original-csv" / src.relative_to(ROOT / "results"))
    make_source_workbook()
    for src, name in [
        (ROOT / "reports/reporting-checklist-mapping.md", "reporting-checklist-mapping.md"),
        (ROOT / "reports/figure-source-data-guide.md", "figure-source-data-guide.md"),
        (ROOT / "reports/independent-diagnostic-figure-guide.md", "supplementary-figure-guide.md"),
        (ROOT / "results/submission-figure-validation.json", "external-validation-figure-validation.json"),
        (ROOT / "results/independent-diagnostic-figures/validation-report.json", "diagnostic-figure-validation.json"),
        (ROOT / "results/delivery/submission-manuscript-validation.json", "manuscript-validation.json"),
    ]:
        target = "06-reporting" if src.suffix == ".md" else "07-validation"
        copy(src, PACKAGE / target / name)
    make_readme(); make_manifest(); zip_package()
    print(f"Package: {PACKAGE}")
    print(f"ZIP: {ZIP_PATH} ({ZIP_PATH.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
