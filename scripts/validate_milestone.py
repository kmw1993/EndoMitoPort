#!/usr/bin/env python3
"""Validate milestone 1 before public data acquisition starts."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def check(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def main() -> None:
    errors: list[str] = []
    warnings: list[str] = []
    required = [
        ROOT / "protocol" / "research-charter.md",
        ROOT / "protocol" / "analysis-config.yaml",
        ROOT / "data-catalog" / "datasets.csv",
        ROOT / "data-catalog" / "frozen-cohort-roles.csv",
        ROOT / "gene-modules" / "modules-v1.0.0.csv",
        ROOT / "gene-modules" / "modules-v1.0.0.gmt",
        ROOT / "gene-modules" / "modules-v1.0.0.json",
        ROOT / "gene-modules" / "freeze_validation_v1.json",
    ]
    for path in required:
        check(path.exists() and path.stat().st_size > 0, f"Missing or empty: {path.relative_to(ROOT)}", errors)

    if errors:
        print(json.dumps({"status": "failed", "errors": errors}, indent=2))
        raise SystemExit(1)

    catalog = load_csv(ROOT / "data-catalog" / "datasets.csv")
    roles = load_csv(ROOT / "data-catalog" / "frozen-cohort-roles.csv")
    modules = load_csv(ROOT / "gene-modules" / "modules-v1.0.0.csv")
    module_json = json.loads((ROOT / "gene-modules" / "modules-v1.0.0.json").read_text(encoding="utf-8-sig"))
    freeze = json.loads((ROOT / "gene-modules" / "freeze_validation_v1.json").read_text(encoding="utf-8-sig"))

    catalog_ids = {row["cohort_id"] for row in catalog}
    role_ids = {row["cohort_id"] for row in roles}
    check(catalog_ids == role_ids, "Frozen roles do not cover the full catalog exactly.", errors)
    check(len({row["frozen_role"] for row in roles}) == len(roles), "Frozen roles must be unique.", errors)

    tissue_roles = [row for row in roles if row["role_class"] != "perturbation_support"]
    disease_contexts = {row["disease"] for row in catalog if row["cohort_id"] in {r["cohort_id"] for r in tissue_roles} and row["assay"] in {"scRNA-seq", "scRNA-seq and snRNA-seq"}}
    vascular_beds = {row["vascular_bed"] for row in catalog if row["cohort_id"] in {r["cohort_id"] for r in tissue_roles}}
    replication_roles = [row for row in roles if "replication" in row["frozen_role"]]
    spatial_accessible = [row for row in catalog if "spatial" in row["role"] and row["access"] == "public"]
    check(len(disease_contexts) >= 3 or len(vascular_beds) >= 2, "Continue criterion lacks disease contexts or vascular beds.", errors)
    check(len(replication_roles) >= 2, "Fewer than two replication cohorts are frozen.", errors)
    check(len(spatial_accessible) >= 1, "No public spatial cohort is prespecified.", errors)

    machine_ids = {row["machine_id"] for row in modules}
    module_genes = {
        gene
        for row in modules
        for gene in row["genes_pipe"].split("|")
        if gene
    }
    membership_count = sum(len([gene for gene in row["genes_pipe"].split("|") if gene]) for row in modules)
    check(len(machine_ids) == 19, f"Expected 19 scoring modules, found {len(machine_ids)}.", errors)
    check(len(modules) == 19, f"Expected 19 module rows, found {len(modules)}.", errors)
    check(membership_count == 308, f"Expected 308 memberships, found {membership_count}.", errors)
    check(len(module_genes) == 273, f"Expected 273 unique genes, found {len(module_genes)}.", errors)
    check(freeze.get("validation_errors") == [], "Frozen module validation contains errors.", errors)
    check(freeze.get("scoring_modules") == 19, "Frozen validation module count mismatch.", errors)
    check(isinstance(module_json, (dict, list)) and bool(module_json), "Module JSON is invalid or empty.", errors)

    if any(row["cohort_id"] == "GSE294466" and row["download_priority"] == "blocked" for row in catalog):
        warnings.append("Public spatial cohort is prespecified but acquisition is deferred because only 20 GB disk is available.")

    report = {
        "status": "passed" if not errors else "failed",
        "errors": errors,
        "warnings": warnings,
        "catalog_rows": len(catalog),
        "frozen_roles": len(roles),
        "disease_contexts": sorted(disease_contexts),
        "vascular_beds": sorted(vascular_beds),
        "replication_roles": len(replication_roles),
        "public_spatial_cohorts": [row["cohort_id"] for row in spatial_accessible],
        "module_rows": len(modules),
        "module_memberships": membership_count,
        "unique_module_genes": len(module_genes),
        "artifact_sha256": {
            str(path.relative_to(ROOT)): sha256(path) for path in required
        },
    }
    out = ROOT / "results" / "milestone-1-validation.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
