#!/usr/bin/env python3
"""Score audited datasets and freeze prospective cohort roles."""

from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data-catalog" / "datasets.csv"
OUTPUT = ROOT / "data-catalog" / "frozen-cohort-roles.csv"
REPORT = ROOT / "results" / "cohort-role-freeze-report.json"

# Scores are prospectively assigned from the audited GEO/EGA records. Cultured
# perturbations use a separate relevance classification and are not discovery cohorts.
AUDIT = {
    "GSE159677": dict(primary=2, donors=1, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=1, phenotype=2, inference=2, replication=0),
    "GSE131778": dict(primary=2, donors=1, comparison=0, matrix=2, metadata=2, confounding=2, endothelial=1, phenotype=1, inference=2, replication=1),
    "GSE155512": dict(primary=2, donors=1, comparison=0, matrix=2, metadata=1, confounding=2, endothelial=0, phenotype=1, inference=1, replication=1),
    "GSE169471": dict(primary=2, donors=2, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=2, phenotype=2, inference=2, replication=0),
    "GSE210248": dict(primary=2, donors=1, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=1, phenotype=2, inference=2, replication=1),
    "GSE228643": dict(primary=2, donors=1, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=1, phenotype=2, inference=2, replication=1),
    "GSE183852": dict(primary=2, donors=3, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=2, phenotype=2, inference=2, replication=1),
    "GSE294466": dict(primary=2, donors=3, comparison=2, matrix=2, metadata=2, confounding=2, endothelial=2, phenotype=2, inference=2, replication=1),
    "EGAD50000002681": dict(primary=2, donors=3, comparison=2, matrix=0, metadata=1, confounding=2, endothelial=1, phenotype=2, inference=2, replication=1),
}

FROZEN_ROLE = {
    "GSE159677": "arterial_discovery",
    "GSE131778": "arterial_replication_1",
    "GSE155512": "arterial_replication_2_supportive",
    "GSE169471": "pah_discovery",
    "GSE210248": "pah_replication",
    "GSE228643": "pah_cross_etiology",
    "GSE183852": "cardiac_generalization_locked_projection",
    "GSE294466": "arterial_spatial_validation_deferred_storage",
    "EGAD50000002681": "pah_spatial_optional_controlled",
}

PERTURBATIONS = {
    "GSE122042": "real_perturbation_opa1",
    "GSE297418": "real_perturbation_mitoperturb",
    "GSE277816": "real_perturbation_sting_ortholog_support",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    rows = list(csv.DictReader(INPUT.open(encoding="utf-8-sig", newline="")))
    output_rows = []
    missing = []
    for row in rows:
        cohort = row["cohort_id"]
        if cohort in PERTURBATIONS:
            output_rows.append({
                "cohort_id": cohort,
                "quality_score": "NA",
                "hard_exclusion": "false",
                "frozen_role": PERTURBATIONS[cohort],
                "role_class": "perturbation_support",
                "access_status": row["access"],
                "download_priority": row["download_priority"],
                "decision_note": "Cultured or non-primary discovery material; direction validation only.",
            })
            continue
        audit = AUDIT.get(cohort)
        if audit is None:
            missing.append(cohort)
            continue
        score = sum(audit.values())
        role = FROZEN_ROLE[cohort]
        if score >= 16:
            role_class = "primary_or_high_priority_validation"
        elif score >= 12:
            role_class = "validation_or_reference"
        elif score >= 8:
            role_class = "supportive_or_exploratory"
        else:
            role_class = "excluded_from_state_discovery"
        output_rows.append({
            "cohort_id": cohort,
            "quality_score": score,
            "hard_exclusion": "false",
            "frozen_role": role,
            "role_class": role_class,
            "access_status": row["access"],
            "download_priority": row["download_priority"],
            "decision_note": row["limitations"],
        })

    if missing:
        raise SystemExit(f"Datasets without prospective audit: {', '.join(missing)}")

    fields = list(output_rows[0])
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)

    report = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "input_sha256": sha256(INPUT),
        "output_sha256": sha256(OUTPUT),
        "rows": len(output_rows),
        "tissue_cohorts": len(AUDIT),
        "perturbation_resources": len(PERTURBATIONS),
        "roles_frozen": True,
        "notes": [
            "GSE294466 remains a prespecified spatial validation cohort but acquisition is deferred because the archive exceeds available disk.",
            "EGAD50000002681 is optional and controlled-access; it is not a completion prerequisite.",
            "GSE183852 is projection-only and cannot be used to retrain state definitions.",
        ],
    }
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
