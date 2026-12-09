#!/usr/bin/env python3

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

ROLE_RULES = [
    ("protocol/", "frozen protocol or manuscript resource"),
    ("gene-modules/", "frozen module library"),
    ("data-catalog/", "dataset provenance and role catalog"),
    ("metadata/", "sample metadata"),
    ("scripts/", "reproducible analysis code"),
    ("results/", "structured analysis result or checkpoint"),
    ("figures/", "rendered figure"),
    ("environment/", "software environment documentation"),
]

INCLUDE_SUFFIXES = {".csv", ".gz", ".json", ".md", ".txt", ".yaml", ".yml", ".gmt", ".py", ".R", ".png", ".pdf", ".svg", ".docx"}
EXCLUDE_PARTS = {"data/raw", "data/processed"}
EXCLUDE_FILES = {
    "results/delivery/artifact-manifest.csv",
    "results/delivery/artifact-manifest-summary.json",
    "results/delivery/artifact-manifest-run.json",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def role_for(relative: str) -> str:
    for prefix, role in ROLE_RULES:
        if relative.startswith(prefix):
            return role
    return "project artifact"


def main() -> None:
    rows = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix not in INCLUDE_SUFFIXES:
            continue
        relative = path.relative_to(ROOT).as_posix()
        if any(relative.startswith(part) for part in EXCLUDE_PARTS) or relative in EXCLUDE_FILES:
            continue
        rows.append({
            "path": relative,
            "role": role_for(relative),
            "size_bytes": path.stat().st_size,
            "sha256": sha256(path),
        })

    output_dir = ROOT / "results" / "delivery"
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "artifact-manifest.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["path", "role", "size_bytes", "sha256"])
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "status": "complete",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "artifact_count": len(rows),
        "total_size_bytes": sum(row["size_bytes"] for row in rows),
        "role_counts": {},
        "manifest": csv_path.relative_to(ROOT).as_posix(),
        "excluded": sorted(EXCLUDE_PARTS | EXCLUDE_FILES),
    }
    for row in rows:
        summary["role_counts"][row["role"]] = summary["role_counts"].get(row["role"], 0) + 1

    json_path = output_dir / "artifact-manifest-summary.json"
    json_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    # Verify uniqueness and digest shape before reporting completion.
    paths = [row["path"] for row in rows]
    if len(paths) != len(set(paths)):
        raise RuntimeError("Duplicate paths in artifact manifest")
    if not all(len(row["sha256"]) == 64 for row in rows):
        raise RuntimeError("Invalid SHA256 digest in artifact manifest")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
