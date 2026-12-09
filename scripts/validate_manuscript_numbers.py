#!/usr/bin/env python3

import csv
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "manuscript" / "full-manuscript-draft.md"


def read_csv(relative: str):
    path = ROOT / relative
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def find(rows, **conditions):
    matches = [row for row in rows if all(row[key] == value for key, value in conditions.items())]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one row for {conditions}, observed {len(matches)}")
    return matches[0]


def main() -> None:
    text = RESULTS.read_text(encoding="utf-8")
    normalized_text = text.replace("−", "-")
    checks = []

    rep = find(
        read_csv("results/GSE210248-replication/replication-summary.csv"),
        cell_set="primary_author_and_strict",
        analysis_set="all_donors_minimum_10",
    )
    checks.extend([
        ("PAH concordant modules", "five of 19", int(rep["modules_direction_concordant"]) == 5),
        ("PAH concordance", f'{float(rep["concordance_fraction"]):.3f}', f'{float(rep["concordance_fraction"]):.3f}' in normalized_text),
        ("PAH effect correlation", f'{float(rep["effect_correlation"]):.3f}', f'{float(rep["effect_correlation"]):.3f}' in normalized_text),
    ])

    cross = find(
        read_csv("results/GSE228643-cross-etiology/cross-etiology-summary.csv"),
        analysis_set="primary_minimum_30_cells",
    )
    checks.extend([
        ("PHPF discovery correlation", f'{float(cross["spearman_discovery"]):.3f}', f'{float(cross["spearman_discovery"]):.3f}' in normalized_text),
        ("PHPF replication correlation", f'{float(cross["spearman_replication"]):.3f}', f'{float(cross["spearman_replication"]):.3f}' in normalized_text),
        ("three-way modules", "two of 19", int(cross["three_way_same_direction"]) == 2),
    ])

    arterial = read_csv("results/arterial-projection-negative-controls/negative-control-summary.csv")[0]
    checks.extend([
        ("arterial empirical P", f'{float(arterial["empirical_p_mean_greater"]):.3f}', f'{float(arterial["empirical_p_mean_greater"]):.3f}' in text),
        ("arterial random positive", f'{100 * float(arterial["null_all_positive_fraction"]):.0f}%', f'{100 * float(arterial["null_all_positive_fraction"]):.0f}%' in text),
    ])

    reliability = read_csv("results/module-reliability-benchmark/cohort-module-reliability.csv")
    checks.extend([
        ("reliability rows", "76", len(reliability) == 76 and "76 cohort–module" in text),
        ("technical stable", "23", sum(row["technically_stable"] == "TRUE" for row in reliability) == 23 and "23 met" in text),
        ("highly stable", "20", sum(row["highly_stable"] == "TRUE" for row in reliability) == 20 and "20 remained" in text),
    ])

    outer = read_csv("results/unsupervised-model-benchmark/outer-cohort-performance.csv")
    for cohort, expected_pca, expected_nmf in [
        ("GSE159677", 0.674, 0.755),
        ("GSE169471", 0.631, 0.650),
        ("GSE210248", 0.617, 0.692),
        ("GSE228643", 0.628, 0.668),
    ]:
        pca = find(outer, held_out_cohort=cohort, model="pca")
        nmf = find(outer, held_out_cohort=cohort, model="nmf")
        checks.append((f"{cohort} PCA RMSE", f"{expected_pca:.3f}", round(float(pca["mean_normalized_rmse"]), 3) == expected_pca and f"{expected_pca:.3f}" in text))
        checks.append((f"{cohort} NMF RMSE", f"{expected_nmf:.3f}", round(float(nmf["mean_normalized_rmse"]), 3) == expected_nmf and f"{expected_nmf:.3f}" in text))

    checks.extend([
        ("Author summary", "present", "## Author summary" in text),
        ("reference count", "50", text.count("doi:") == 50),
        ("PH-PF terminology", "PH-PF without PHPF", "PH-PF" in text and "PHPF" not in text),
        ("GSE228643 original publication DOI", "10.1038/s42003-026-10204-0", "10.1038/s42003-026-10204-0" in text),
        ("GSE210248 publication DOI", "10.1172/jci.insight.153471", "10.1172/jci.insight.153471" in text),
    ])

    failures = [name for name, _, passed in checks if not passed]
    report = {
        "status": "passed" if not failures else "failed",
        "checks": [{"name": name, "expected": expected, "passed": passed} for name, expected, passed in checks],
        "failures": failures,
    }
    output = ROOT / "results" / "delivery" / "manuscript-number-validation.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
