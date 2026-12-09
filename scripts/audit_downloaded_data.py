#!/usr/bin/env python3
"""Audit downloaded public files without materializing large archives."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import tarfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
MANIFEST = ROOT / "data-catalog" / "file-manifest.csv"
OUT_JSON = ROOT / "results" / "download-audit.json"
OUT_CSV = ROOT / "results" / "downloaded-matrix-inventory.csv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def tar_members(path: Path) -> list[dict[str, object]]:
    with tarfile.open(path, "r:*") as archive:
        return [{"name": m.name, "size_bytes": m.size} for m in archive.getmembers() if m.isfile()]


def delimited_shape(path: Path) -> tuple[int, int, str]:
    with gzip.open(path, "rt", errors="replace") as handle:
        header = handle.readline().rstrip("\n")
        second = handle.readline().rstrip("\n")
    delimiter = "\t" if header.count("\t") > header.count(",") else ","
    return len(header.split(delimiter)), len(second.split(delimiter)), delimiter


def h5_members_from_tar(path: Path) -> list[dict[str, object]]:
    rows = []
    with tarfile.open(path, "r:*") as archive:
        for member in archive.getmembers():
            if not member.name.endswith(".h5"):
                continue
            source = archive.extractfile(member)
            if source is None:
                continue
            # h5py needs a seekable object. Loading one compressed H5 member at a time
            # bounds memory and avoids duplicating the full archive on disk.
            import io

            with h5py.File(io.BytesIO(source.read()), "r") as handle:
                matrix = handle["matrix"]
                rows.append(
                    {
                        "name": member.name,
                        "genes": int(matrix["shape"][0]),
                        "barcodes": int(matrix["shape"][1]),
                        "nnz": int(len(matrix["data"])),
                    }
                )
    return rows


def main() -> None:
    manifest_rows = list(csv.DictReader(MANIFEST.open(encoding="utf-8-sig", newline="")))
    file_rows = []
    errors = []
    inventory = []
    for row in manifest_rows:
        path = ROOT / row["local_path"]
        entry = {
            "cohort_id": row["cohort_id"],
            "local_path": row["local_path"],
            "exists": path.exists(),
            "manifest_size_bytes": int(row["size_bytes"]),
        }
        if not path.exists():
            errors.append(f"Missing manifest file: {row['local_path']}")
            file_rows.append(entry)
            continue
        entry["observed_size_bytes"] = path.stat().st_size
        entry["size_match"] = path.stat().st_size == int(row["size_bytes"])
        entry["sha256_match"] = sha256(path) == row["sha256"]
        if not entry["size_match"] or not entry["sha256_match"]:
            errors.append(f"Manifest mismatch: {row['local_path']}")
        if ".tar" in path.name:
            try:
                members = tar_members(path)
                entry["archive_members"] = len(members)
                entry["archive_uncompressed_bytes"] = sum(int(m["size_bytes"]) for m in members)
                if row["cohort_id"] == "GSE169471":
                    for h5 in h5_members_from_tar(path):
                        inventory.append(
                            {
                                "cohort_id": row["cohort_id"],
                                "file": h5["name"],
                                "format": "10x_raw_h5",
                                "genes": h5["genes"],
                                "cells_or_barcodes": h5["barcodes"],
                                "nnz": h5["nnz"],
                                "sample_hint": re.sub(r"_raw_feature_bc_matrix.h5$", "", h5["name"]),
                            }
                        )
                else:
                    for member in members:
                        name = str(member["name"])
                        if any(token in name for token in ("matrix.mtx", "matrix.txt")):
                            inventory.append(
                                {
                                    "cohort_id": row["cohort_id"],
                                    "file": name,
                                    "format": "10x_mtx" if "matrix.mtx" in name else "dense_text_gz",
                                    "genes": "",
                                    "cells_or_barcodes": "",
                                    "nnz": "",
                                    "sample_hint": name.split("_matrix")[0],
                                }
                            )
            except Exception as exc:
                errors.append(f"Archive audit failed for {path.name}: {exc}")
        elif path.suffix == ".gz":
            try:
                header_fields, row_fields, delimiter = delimited_shape(path)
                entry["header_fields"] = header_fields
                entry["row_fields"] = row_fields
                entry["delimiter"] = "tab" if delimiter == "\t" else "comma"
                inventory.append(
                    {
                        "cohort_id": row["cohort_id"],
                        "file": path.name,
                        "format": "wide_delimited_gz",
                        "genes": "",
                        "cells_or_barcodes": max(header_fields, row_fields) - 1,
                        "nnz": "",
                        "sample_hint": "",
                    }
                )
            except Exception as exc:
                errors.append(f"Delimited audit failed for {path.name}: {exc}")
        file_rows.append(entry)

    partials = [
        {"path": p.relative_to(ROOT).as_posix(), "size_bytes": p.stat().st_size}
        for p in RAW.glob("*/*.part")
    ]
    report = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "status": "passed" if not errors and not partials else "failed",
        "manifest_files": len(file_rows),
        "cohorts_downloaded": sorted({r["cohort_id"] for r in manifest_rows}),
        "partial_files": partials,
        "errors": errors,
        "files": file_rows,
    }
    OUT_JSON.write_text(json.dumps(report, indent=2), encoding="utf-8")
    fields = ["cohort_id", "file", "format", "genes", "cells_or_barcodes", "nnz", "sample_hint"]
    with OUT_CSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(inventory)
    print(json.dumps({k: report[k] for k in ["status", "manifest_files", "cohorts_downloaded", "partial_files", "errors"]}, indent=2))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
