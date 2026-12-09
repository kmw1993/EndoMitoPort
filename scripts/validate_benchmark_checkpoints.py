#!/usr/bin/env python3

import csv
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

FILES = {
    "milestone": "results/milestone-1-validation.json",
    "stage2": "results/checkpoint-2026-08-04-stage2.md",
    "stage3": "results/checkpoint-2026-08-04-stage3.md",
    "stage4": "results/checkpoint-2026-08-04-stage4.md",
    "stage5": "results/checkpoint-2026-08-04-stage5.md",
    "stage6": "results/checkpoint-2026-08-04-stage6.md",
    "stage7": "results/checkpoint-2026-08-04-stage7.md",
    "stage8": "results/checkpoint-2026-08-04-stage8.md",
    "annotation_freeze": "protocol/endothelial-annotation-freeze-v2.json",
    "reliability_freeze": "protocol/module-reliability-benchmark-freeze.json",
    "model_freeze": "protocol/unsupervised-model-benchmark-freeze.json",
    "portability_matrix": "results/portability-benchmark/module-portability-benchmark.csv",
    "reliability_matrix": "results/module-reliability-benchmark/cohort-module-reliability.csv",
    "classification": "results/module-reliability-benchmark/module-reliability-portability-classification.csv",
    "model_outer": "results/unsupervised-model-benchmark/outer-cohort-performance.csv",
    "model_inner": "results/unsupervised-model-benchmark/inner-rank-selection.csv",
    "model_random": "results/unsupervised-model-benchmark/random-subspace-null.csv.gz",
    "model_predictions": "results/unsupervised-model-benchmark/external-predictions.csv.gz",
    "figure1": "figures/portability-benchmark/figure1-portability-benchmark.png",
    "figure2": "figures/module-reliability-benchmark/figure2-module-reliability.png",
    "figure3": "figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.png",
    "study_flow": "figures/study-flow/figure0-study-flow.svg",
    "full_manuscript_md": "manuscript/full-manuscript-draft.md",
    "full_manuscript_docx": "manuscript/full-manuscript-draft.docx",
    "end_to_end_report": "reports/end-to-end-benchmark-report.md",
    "figure_guide": "reports/figure-source-data-guide.md",
    "artifact_manifest": "results/delivery/artifact-manifest.csv",
    "manuscript_validation": "results/delivery/manuscript-number-validation.json",
    "references": "manuscript/references.md",
    "cohort_publications": "data-catalog/cohort-publication-mapping.csv",
    "journal_fit": "reports/journal-fit-assessment-2026-08-04.md",
    "reproduction_entry": "scripts/reproduce_delivery.py",
    "submission_md": "manuscript/submission-manuscript.md",
    "submission_docx": "manuscript/submission-manuscript-with-figures.docx",
    "submission_validation": "results/delivery/submission-manuscript-validation.json",
}

EXPECTED_ROWS = {
    "portability_matrix": 19,
    "reliability_matrix": 76,
    "classification": 19,
    "model_outer": 12,
    "model_inner": 8,
    "model_random": 2000,
    "model_predictions": 1368,
}


def count_csv_rows(path: Path) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return max(sum(1 for _ in csv.reader(handle)) - 1, 0)


def main() -> None:
    errors = []
    sizes = {}
    for key, relative in FILES.items():
        path = ROOT / relative
        if not path.is_file():
            errors.append(f"missing: {relative}")
            continue
        sizes[key] = path.stat().st_size
        if path.stat().st_size == 0:
            errors.append(f"empty: {relative}")

    for key, expected in EXPECTED_ROWS.items():
        path = ROOT / FILES[key]
        if path.is_file():
            observed = count_csv_rows(path)
            if observed != expected:
                errors.append(f"row count {key}: expected {expected}, observed {observed}")

    audit_path = ROOT / "results/module-reliability-benchmark/analysis-audit.json"
    if audit_path.is_file():
        audit = json.loads(audit_path.read_text(encoding="utf-8"))
        if audit.get("modules") != 19 or audit.get("bootstrap_iterations") != 1000:
            errors.append("reliability audit parameters differ from freeze")
    else:
        errors.append("missing reliability analysis audit")

    result = {"status": "passed" if not errors else "failed", "errors": errors, "artifact_sizes": sizes}
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(1 if errors else 0)


if __name__ == "__main__":
    main()
