#!/usr/bin/env python3

import csv
import hashlib
import json
import re
import shutil
import zipfile
from pathlib import Path

import xlsxwriter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "submission-assets"
STAGE = OUT / "staging"

FIGURES = [
    ("Figure-01-Study-Flow.svg", ROOT / "figures/study-flow/figure0-study-flow.svg"),
    ("Figure-02-Endothelial-Purity.pdf", ROOT / "figures/endothelial-purity-gate-sensitivity/endothelial-purity-gate-sensitivity.pdf"),
    ("Figure-03-Annotation-Revision.pdf", ROOT / "figures/donor-dominance-annotation-revision/donor-dominance-annotation-revision.pdf"),
    ("Figure-04-PAH-Replication.pdf", ROOT / "figures/GSE210248-independent-PAH/GSE210248-independent-PAH-replication.pdf"),
    ("Figure-05-PH-PF-Cross-Etiology.pdf", ROOT / "figures/GSE228643-cross-etiology/GSE228643-PH-PF-cross-etiology.pdf"),
    ("Figure-06-Arterial-Negative-Controls.pdf", ROOT / "figures/GSE155512-arterial-controls/GSE155512-arterial-projection-controls.pdf"),
    ("Figure-07-Module-Reliability.pdf", ROOT / "figures/module-reliability-benchmark/figure2-module-reliability.pdf"),
    ("Figure-08-Covariance-Reconstruction.pdf", ROOT / "figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.pdf"),
    ("Supplementary-Figure-01-Scoring-Bootstrap.pdf", ROOT / "figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.pdf"),
    ("Supplementary-Figure-02-Gene-Withdrawal.pdf", ROOT / "figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.pdf"),
    ("Supplementary-Figure-03-Model-Calibration.pdf", ROOT / "figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.pdf"),
]

SOURCE_DIRS = [
    ROOT / "results/endothelial-purity-gate-sensitivity-figure",
    ROOT / "results/donor-dominance-annotation-revision-figure",
    ROOT / "results/submission-figure-source-data",
    ROOT / "results/module-reliability-benchmark",
    ROOT / "results/unsupervised-model-benchmark",
    ROOT / "results/independent-diagnostic-figures",
]

CODE_DIRS = ["scripts", "protocol", "gene-modules", "environment", "data-catalog", "metadata"]
CODE_SUFFIXES = {".R", ".py", ".md", ".json", ".yaml", ".yml", ".csv", ".gmt", ".txt"}


def require(path: Path) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty required file: {path}")


def copy(src: Path, dst: Path) -> None:
    require(src)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_manifest(folder: Path) -> None:
    rows = []
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.name not in {"MANIFEST.csv", "SHA256SUMS.txt"}:
            rows.append((path.relative_to(folder).as_posix(), path.stat().st_size, sha256(path)))
    with (folder / "MANIFEST.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["relative_path", "size_bytes", "sha256"])
        writer.writerows(rows)
    with (folder / "SHA256SUMS.txt").open("w", encoding="utf-8") as handle:
        for relative, _, digest in rows:
            handle.write(f"{digest}  {relative}\n")


def zip_folder(folder: Path, output: Path) -> None:
    output.unlink(missing_ok=True)
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(folder))


def build_figures() -> tuple[Path, int]:
    folder = STAGE / "figures"
    for name, src in FIGURES:
        subfolder = "supplementary" if name.startswith("Supplementary") else "main"
        copy(src, folder / subfolder / name)
    copy(ROOT / "results/delivery/submission-figure-appendix.md", folder / "Figure-Legends.md")
    copy(ROOT / "results/submission-figure-validation.json", folder / "validation/Main-Figure-Validation.json")
    copy(ROOT / "results/independent-diagnostic-figures/validation-report.json", folder / "validation/Supplementary-Figure-Validation.json")
    (folder / "README.md").write_text(
        "# Submission figures\n\n"
        "This archive contains the eight main and three supplementary figures used by the current manuscript. "
        "Figure 1 is an editable vector study-design diagram. Figures 2-8 and Supplementary Figures 1-3 are "
        "data-derived results supplied as publication-ready vector PDFs. Figure legends and validation reports are included.\n",
        encoding="utf-8",
    )
    write_manifest(folder)
    output = OUT / "endothelial-mitochondrial-atlas-submission-figures.zip"
    zip_folder(folder, output)
    return output, len(FIGURES)


def parse_manuscript_tables() -> list[tuple[str, list[list[str]]]]:
    text = (ROOT / "manuscript/submission-manuscript.md").read_text(encoding="utf-8")
    section = text[text.index("# Tables") :]
    lines = section.splitlines()
    tables = []
    index = 0
    while index < len(lines):
        if lines[index].startswith("## Table "):
            title = lines[index][3:].strip()
            index += 1
            while index < len(lines) and not lines[index].startswith("|"):
                index += 1
            table_lines = []
            while index < len(lines) and lines[index].startswith("|"):
                table_lines.append(lines[index])
                index += 1
            rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in table_lines]
            if len(rows) >= 2:
                tables.append((title, [rows[0]] + rows[2:]))
        else:
            index += 1
    if len(tables) != 4:
        raise RuntimeError(f"Expected four manuscript tables, observed {len(tables)}")
    return tables


def make_table_workbook(path: Path) -> None:
    workbook = xlsxwriter.Workbook(path)
    header = workbook.add_format({"bold": True, "bg_color": "#DCE6F1", "border": 1, "text_wrap": True})
    body = workbook.add_format({"border": 1, "text_wrap": True, "valign": "top"})
    for number, (title, rows) in enumerate(parse_manuscript_tables(), 1):
        sheet = workbook.add_worksheet(f"Table {number}")
        sheet.write(0, 0, title, header)
        for row_index, row in enumerate(rows, 2):
            for column_index, value in enumerate(row):
                sheet.write(row_index, column_index, value, header if row_index == 2 else body)
        sheet.freeze_panes(3, 0)
        sheet.set_column(0, max(len(rows[0]) - 1, 0), 25)
    workbook.close()


def make_source_workbook(path: Path, csv_files: list[Path]) -> None:
    workbook = xlsxwriter.Workbook(path, {"constant_memory": True})
    header = workbook.add_format({"bold": True, "bg_color": "#DCE6F1", "border": 1})
    readme = workbook.add_worksheet("README")
    readme.write_row(0, 0, ["Scope", "Panel-level source data for Figures 2-8 and Supplementary Figures 1-3."], header)
    readme.write_row(1, 0, ["Figure 1", "Conceptual study-design diagram; no quantitative panel table."])
    readme.write_row(2, 0, ["Provenance", "Worksheets reproduce validated project CSV outputs without re-estimation."])
    readme.set_column(0, 0, 18)
    readme.set_column(1, 1, 95)
    index_rows = []
    used = {"README", "INDEX"}
    for number, src in enumerate(csv_files, 1):
        base = re.sub(r"[^A-Za-z0-9-]", "-", src.stem)[:22]
        sheet_name = f"D{number:02d}-{base}"[:31]
        while sheet_name in used:
            sheet_name = f"D{number:02d}-{base[:18]}-{len(used)}"[:31]
        used.add(sheet_name)
        worksheet = workbook.add_worksheet(sheet_name)
        row_count = 0
        with src.open("r", encoding="utf-8-sig", newline="") as handle:
            for row_index, row in enumerate(csv.reader(handle)):
                worksheet.write_row(row_index, 0, row, header if row_index == 0 else None)
                row_count = row_index
        worksheet.freeze_panes(1, 0)
        index_rows.append([sheet_name, src.relative_to(ROOT).as_posix(), max(0, row_count)])
    index = workbook.add_worksheet("INDEX")
    index.write_row(0, 0, ["Worksheet", "Project source CSV", "Data rows"], header)
    for row_index, row in enumerate(index_rows, 1):
        index.write_row(row_index, 0, row)
    index.set_column(0, 0, 31)
    index.set_column(1, 1, 100)
    workbook.close()


def build_tables() -> tuple[Path, int]:
    folder = STAGE / "tables"
    folder.mkdir(parents=True, exist_ok=True)
    make_table_workbook(folder / "Manuscript-Tables-1-to-4.xlsx")
    csv_files = []
    for source_dir in SOURCE_DIRS:
        csv_files.extend(sorted(source_dir.rglob("*.csv")))
    csv_files = sorted(set(csv_files))
    make_source_workbook(folder / "Figure-Source-Data.xlsx", csv_files)
    for src in csv_files:
        copy(src, folder / "original-csv" / src.relative_to(ROOT / "results"))
    copy(ROOT / "results/delivery/submission-figure-appendix.md", folder / "Figure-and-Table-Legends.md")
    (folder / "README.md").write_text(
        "# Submission tables and source data\n\n"
        "`Manuscript-Tables-1-to-4.xlsx` contains the four editable manuscript tables. "
        "`Figure-Source-Data.xlsx` consolidates panel-level source data for the data-derived figures. "
        "The original validated CSV hierarchy is retained for machine-readable reuse.\n",
        encoding="utf-8",
    )
    write_manifest(folder)
    output = OUT / "endothelial-mitochondrial-atlas-submission-tables.zip"
    zip_folder(folder, output)
    return output, len(csv_files)


def build_code() -> tuple[Path, int]:
    folder = STAGE / "code"
    file_count = 0
    for directory in CODE_DIRS:
        source_root = ROOT / directory
        for src in sorted(source_root.rglob("*")):
            if not src.is_file() or src.suffix not in CODE_SUFFIXES or "__pycache__" in src.parts:
                continue
            copy(src, folder / src.relative_to(ROOT))
            file_count += 1
    for src in [
        ROOT / "reports/figure-source-data-guide.md",
        ROOT / "reports/independent-diagnostic-figure-guide.md",
        ROOT / "reports/reporting-checklist-mapping.md",
    ]:
        copy(src, folder / "reports" / src.name)
        file_count += 1
    (folder / "README.md").write_text(
        "# Reproducible analysis code\n\n"
        "This archive contains the R and Python analysis, figure-generation, manuscript-build and validation scripts, "
        "together with frozen protocols, module definitions, metadata, dataset provenance and environment documentation.\n\n"
        "Raw and processed public expression matrices are intentionally excluded because of size and redistribution constraints. "
        "Dataset accession numbers, source URLs and checksums are provided under `data-catalog`. Run commands from the project root "
        "using the software versions documented under `environment` and the frozen parameters under `protocol`.\n\n"
        "The gene-withdrawal analyses are model sensitivity analyses and must not be described as experimental gene knockout or causal validation.\n",
        encoding="utf-8",
    )
    write_manifest(folder)
    output = OUT / "endothelial-mitochondrial-atlas-submission-code.zip"
    zip_folder(folder, output)
    return output, file_count


def verify_zip(path: Path) -> dict:
    require(path)
    with zipfile.ZipFile(path) as archive:
        bad = archive.testzip()
        names = archive.namelist()
    if bad:
        raise RuntimeError(f"Corrupt ZIP member in {path}: {bad}")
    return {"path": path.name, "size_bytes": path.stat().st_size, "sha256": sha256(path), "members": len(names)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if STAGE.exists():
        shutil.rmtree(STAGE)
    STAGE.mkdir(parents=True)
    figures, figure_count = build_figures()
    tables, source_count = build_tables()
    code, code_count = build_code()
    verification = {
        "status": "passed",
        "figures_in_archive": figure_count,
        "source_csv_files_in_table_archive": source_count,
        "project_files_in_code_archive": code_count,
        "archives": [verify_zip(path) for path in (figures, tables, code)],
    }
    (OUT / "submission-assets-validation.json").write_text(json.dumps(verification, indent=2), encoding="utf-8")
    print(json.dumps(verification, indent=2))


if __name__ == "__main__":
    main()
