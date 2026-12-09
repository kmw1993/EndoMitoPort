#!/usr/bin/env python3

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "independent-diagnostic-figures"
FIGURES = ROOT / "figures" / "independent-diagnostic-figures"
SCRIPT = ROOT / "scripts" / "plot_independent_diagnostic_figures.R"

SOURCE_EXPECTATIONS = {
    "scoring-method-effects-source.csv": 228,
    "scoring-method-pairwise-consistency-source.csv": 12,
    "donor-bootstrap-all-methods-source.csv": 228,
    "donor-bootstrap-primary-heatmap-source.csv": 76,
    "gene-jackknife-all-deletions-source.csv": 1208,
    "gene-jackknife-module-summary-source.csv": 76,
    "shared-gene-deletion-source.csv": 76,
    "model-inner-selected-rank-source.csv": 8,
    "model-random-subspace-all-iterations-source.csv": 2000,
    "model-module-reconstruction-all-folds-source.csv": 152,
    "model-module-reconstruction-summary-source.csv": 38,
}

FIGURE_STEMS = (
    "scoring-methods-and-donor-bootstrap",
    "gene-jackknife-and-shared-gene-deletion",
    "model-selection-random-subspaces-and-reconstruction",
)


def row_count(path: Path) -> int:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return max(sum(1 for _ in csv.reader(handle)) - 1, 0)


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def input_row_count(path: Path) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return max(sum(1 for _ in csv.reader(handle)) - 1, 0)


def main() -> None:
    rerender = "--rerender" in sys.argv
    errors = []

    if rerender:
        subprocess.run(["Rscript", str(SCRIPT)], cwd=ROOT, check=True)

    for filename, expected in SOURCE_EXPECTATIONS.items():
        path = RESULTS / filename
        if not path.is_file():
            errors.append(f"missing source data: {path.relative_to(ROOT)}")
            continue
        observed = row_count(path)
        if observed != expected:
            errors.append(f"row count {filename}: expected {expected}, observed {observed}")

    input_checks = {
        "module-effects-three-methods.csv": ("scoring-method-effects-source.csv", ROOT / "results/module-reliability-benchmark/module-effects-three-methods.csv"),
        "donor-bootstrap-reliability.csv": ("donor-bootstrap-all-methods-source.csv", ROOT / "results/module-reliability-benchmark/donor-bootstrap-reliability.csv"),
        "gene-jackknife-results.csv.gz": ("gene-jackknife-all-deletions-source.csv", ROOT / "results/module-reliability-benchmark/gene-jackknife-results.csv.gz"),
        "shared-gene-deletion-results.csv": ("shared-gene-deletion-source.csv", ROOT / "results/module-reliability-benchmark/shared-gene-deletion-results.csv"),
        "inner-rank-selection.csv": ("model-inner-selected-rank-source.csv", ROOT / "results/unsupervised-model-benchmark/inner-rank-selection.csv"),
        "random-subspace-null.csv.gz": ("model-random-subspace-all-iterations-source.csv", ROOT / "results/unsupervised-model-benchmark/random-subspace-null.csv.gz"),
    }
    for label, (exported, original) in input_checks.items():
        if original.is_file() and (RESULTS / exported).is_file():
            if input_row_count(original) != row_count(RESULTS / exported):
                errors.append(f"source row fidelity failed: {label} -> {exported}")

    for stem in FIGURE_STEMS:
        png = FIGURES / f"{stem}.png"
        pdf = FIGURES / f"{stem}.pdf"
        for path in (png, pdf):
            if not path.is_file() or path.stat().st_size == 0:
                errors.append(f"missing or empty figure: {path.relative_to(ROOT)}")
        if png.is_file():
            signature = png.read_bytes()[:8]
            if signature != b"\x89PNG\r\n\x1a\n":
                errors.append(f"invalid PNG signature: {png.relative_to(ROOT)}")
        if pdf.is_file():
            if not pdf.read_bytes().startswith(b"%PDF-"):
                errors.append(f"invalid PDF signature: {pdf.relative_to(ROOT)}")

    source_hashes_before = {
        path.name: digest(path) for path in sorted(RESULTS.glob("*.csv"))
    }
    if rerender and not errors:
        subprocess.run(["Rscript", str(SCRIPT)], cwd=ROOT, check=True)
        source_hashes_after = {
            path.name: digest(path) for path in sorted(RESULTS.glob("*.csv"))
        }
        if source_hashes_before != source_hashes_after:
            errors.append("determinism check failed: source-data hashes changed after rerender")

    result = {
        "status": "passed" if not errors else "failed",
        "errors": errors,
        "checks": {
            "figure_sets": len(FIGURE_STEMS),
            "png_files": sum((FIGURES / f"{stem}.png").is_file() for stem in FIGURE_STEMS),
            "pdf_files": sum((FIGURES / f"{stem}.pdf").is_file() for stem in FIGURE_STEMS),
            "source_csv_files": len(list(RESULTS.glob("*.csv"))),
            "source_hashes": source_hashes_before,
            "rerender_determinism_checked": rerender,
        },
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    output = RESULTS / "validation-report.json"
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(1 if errors else 0)


if __name__ == "__main__":
    main()
