#!/usr/bin/env python3

import hashlib
import json
import math
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
REPORT = RESULTS / "submission-figure-validation.json"


def close(a, b, tol=1e-10):
    return math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


checks = []


def record(name, passed, observed=None, expected=None):
    checks.append({"name": name, "passed": bool(passed), "observed": observed, "expected": expected})


artifacts = [
    FIGURES / "GSE210248-independent-PAH" / "GSE210248-independent-PAH-replication.png",
    FIGURES / "GSE210248-independent-PAH" / "GSE210248-independent-PAH-replication.pdf",
    FIGURES / "GSE228643-cross-etiology" / "GSE228643-PH-PF-cross-etiology.png",
    FIGURES / "GSE228643-cross-etiology" / "GSE228643-PH-PF-cross-etiology.pdf",
    FIGURES / "GSE155512-arterial-controls" / "GSE155512-arterial-projection-controls.png",
    FIGURES / "GSE155512-arterial-controls" / "GSE155512-arterial-projection-controls.pdf",
]
for path in artifacts:
    record(f"artifact exists and is nonempty: {path.relative_to(ROOT)}", path.exists() and path.stat().st_size > 1000,
           path.stat().st_size if path.exists() else None, ">1000 bytes")

pah_cov = pd.read_csv(RESULTS / "GSE210248-replication" / "cell-set-donor-coverage.csv")
pah_sum = pd.read_csv(RESULTS / "GSE210248-replication" / "replication-summary.csv")
pah_src = RESULTS / "submission-figure-source-data" / "GSE210248-independent-PAH"
record("GSE210248 panel A has 18 donor-by-cell-set rows", len(pd.read_csv(pah_src / "panel-A-donor-cell-coverage.csv")) == 18, 18, 18)
record("GSE210248 includes three prespecified cell sets", pah_cov.cell_set.nunique() == 3, int(pah_cov.cell_set.nunique()), 3)
record("GSE210248 includes six independent donors", pah_cov.donor_id.nunique() == 6, int(pah_cov.donor_id.nunique()), 6)
primary = pah_sum[(pah_sum.cell_set == "primary_author_and_strict") & (pah_sum.analysis_set == "all_donors_minimum_10")].iloc[0]
record("GSE210248 primary direction concordance is 5 of 19", int(primary.modules_direction_concordant) == 5,
       int(primary.modules_direction_concordant), 5)
record("GSE210248 primary effect correlation is preserved", close(primary.effect_correlation, -0.443859649122807),
       float(primary.effect_correlation), -0.443859649122807)

cross_cov = pd.read_csv(RESULTS / "GSE228643-cross-etiology" / "donor-coverage.csv")
cross = pd.read_csv(RESULTS / "GSE228643-cross-etiology" / "cross-etiology-effects.csv")
cross_sum = pd.read_csv(RESULTS / "GSE228643-cross-etiology" / "cross-etiology-summary.csv")
cross_src = RESULTS / "submission-figure-source-data" / "GSE228643-cross-etiology"
record("GSE228643 all five donors exceed 30 strict cells", bool((cross_cov.strict_cells >= 30).all()),
       cross_cov.strict_cells.tolist(), "all >=30")
record("GSE228643 primary direction matrix has 57 cells", len(pd.read_csv(cross_src / "panel-C-three-cohort-direction-matrix.csv")) == 57,
       len(pd.read_csv(cross_src / "panel-C-three-cohort-direction-matrix.csv")), 57)
primary_cross = cross[cross.analysis_set == "primary_minimum_30_cells"]
record("GSE228643 tests 19 primary modules", len(primary_cross) == 19, len(primary_cross), 19)
record("GSE228643 has 2 three-way same-direction modules", int(primary_cross.three_way_same_direction.sum()) == 2,
       int(primary_cross.three_way_same_direction.sum()), 2)
primary_cross_sum = cross_sum[cross_sum.analysis_set == "primary_minimum_30_cells"].iloc[0]
record("GSE228643 discovery Spearman value is preserved", close(primary_cross_sum.spearman_discovery, 0.461403508771929),
       float(primary_cross_sum.spearman_discovery), 0.461403508771929)
record("GSE228643 replication Spearman value is preserved", close(primary_cross_sum.spearman_replication, -0.152631578947368),
       float(primary_cross_sum.spearman_replication), -0.152631578947368)

projection = pd.read_csv(RESULTS / "GSE155512-arterial-projection" / "projection-results.csv")
lomo = pd.read_csv(RESULTS / "GSE155512-arterial-projection" / "leave-one-module-out-projection.csv")
null_summary = pd.read_csv(RESULTS / "arterial-projection-negative-controls" / "negative-control-summary.csv").iloc[0]
permutations = pd.read_csv(RESULTS / "arterial-projection-negative-controls" / "paired-label-permutations.csv")
arterial_src = RESULTS / "submission-figure-source-data" / "GSE155512-arterial-controls"
record("GSE155512 full projection has three donors", len(projection) == 3, len(projection), 3)
record("GSE155512 full projection deltas are positive", bool((projection.delta_core_minus_adjacent > 0).all()),
       projection.delta_core_minus_adjacent.tolist(), "all >0")
record("GSE155512 leave-one-module-out has 57 rows", len(lomo) == 57, len(lomo), 57)
record("GSE155512 leave-one-module-out includes nonpositive deltas", bool((lomo.delta_core_minus_adjacent <= 0).any()),
       int((lomo.delta_core_minus_adjacent <= 0).sum()), ">0 nonpositive rows")
record("Matched random-module analysis has 500 iterations", int(null_summary.iterations) == 500,
       int(null_summary.iterations), 500)
record("Matched random-module observed mean is preserved", close(null_summary.observed_mean_delta, 0.175438596491228),
       float(null_summary.observed_mean_delta), 0.175438596491228)
record("Matched random-module empirical P is preserved", close(null_summary.empirical_p_mean_greater, 0.57684630738523),
       float(null_summary.empirical_p_mean_greater), 0.57684630738523)
record("Exact paired-label analysis has 8 configurations", permutations.permutation.nunique() == 8,
       int(permutations.permutation.nunique()), 8)
perm_source = pd.read_csv(arterial_src / "panel-D-exact-paired-label-configurations.csv")
record("All exact paired-label rows carry explicit configuration labels", perm_source.configuration.notna().all(),
       int(perm_source.configuration.notna().sum()), len(perm_source))
record("Only permutation 1 is the observed labeling", permutations.loc[permutations.observed_labeling, "permutation"].nunique() == 1 and
       int(permutations.loc[permutations.observed_labeling, "permutation"].iloc[0]) == 1,
       sorted(permutations.loc[permutations.observed_labeling, "permutation"].unique().tolist()), [1])

report = {
    "status": "pass" if all(check["passed"] for check in checks) else "fail",
    "checks_passed": sum(check["passed"] for check in checks),
    "checks_total": len(checks),
    "checks": checks,
    "artifacts": [
        {"path": str(path.relative_to(ROOT)).replace("\\", "/"), "bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in artifacts if path.exists()
    ],
}
REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"status": report["status"], "checks_passed": report["checks_passed"], "checks_total": report["checks_total"]}))
if report["status"] != "pass":
    for check in checks:
        if not check["passed"]:
            print(f"FAILED: {check['name']}: observed={check['observed']} expected={check['expected']}")
    raise SystemExit(1)
