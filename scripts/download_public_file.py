#!/usr/bin/env python3
"""Download one public file atomically and record its checksum manifest."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import shutil
import tempfile
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data-catalog" / "file-manifest.csv"
FIELDS = ["cohort_id", "source_url", "local_path", "downloaded_at", "size_bytes", "sha256", "license", "notes"]


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def update_manifest(row: dict[str, str]) -> None:
    existing = []
    if MANIFEST.exists() and MANIFEST.stat().st_size:
        with MANIFEST.open(encoding="utf-8-sig", newline="") as handle:
            existing = list(csv.DictReader(handle))
    key = (row["cohort_id"], row["local_path"])
    existing = [r for r in existing if (r["cohort_id"], r["local_path"]) != key]
    existing.append(row)
    existing.sort(key=lambda r: (r["cohort_id"], r["local_path"]))
    with MANIFEST.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(existing)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("cohort_id")
    parser.add_argument("url")
    parser.add_argument("filename")
    parser.add_argument("--expected-size", type=int, default=0)
    parser.add_argument("--notes", default="Public GEO processed data")
    args = parser.parse_args()

    target_dir = ROOT / "data" / "raw" / args.cohort_id
    target_dir.mkdir(parents=True, exist_ok=True)
    target = target_dir / args.filename
    if target.exists() and (not args.expected_size or target.stat().st_size == args.expected_size):
        status = "existing"
    else:
        partials = sorted(target_dir.glob(target.name + ".*.part"), key=lambda p: p.stat().st_size, reverse=True)
        if partials:
            temp = partials[0]
            for stale in partials[1:]:
                stale.unlink()
        else:
            fd, temp_name = tempfile.mkstemp(prefix=target.name + ".", suffix=".part", dir=target_dir)
            os.close(fd)
            temp = Path(temp_name)

        try:
            offset = temp.stat().st_size
            headers = {"User-Agent": "EndoMitoPort-public-data-download/1.0"}
            if offset:
                headers["Range"] = f"bytes={offset}-"
            response = None
            for attempt in range(6):
                request = urllib.request.Request(args.url, headers=headers)
                try:
                    response = urllib.request.urlopen(request, timeout=120)
                    break
                except urllib.error.HTTPError as exc:
                    if exc.code not in {429, 500, 502, 503, 504} or attempt == 5:
                        raise
                    time.sleep(5 * (2**attempt))
            if response is None:
                raise RuntimeError("Download retry loop ended without a response")
            with response:
                if offset and response.status != 206:
                    offset = 0
                    temp.unlink(missing_ok=True)
                mode = "ab" if offset else "wb"
                with temp.open(mode) as output:
                    shutil.copyfileobj(response, output, length=8 * 1024 * 1024)
            if args.expected_size and temp.stat().st_size != args.expected_size:
                raise RuntimeError(f"Size mismatch: expected {args.expected_size}, got {temp.stat().st_size}")
            temp.replace(target)
            status = "resumed" if offset else "downloaded"
        except Exception:
            # Keep the partial file as a restart checkpoint.
            raise

    row = {
        "cohort_id": args.cohort_id,
        "source_url": args.url,
        "local_path": target.relative_to(ROOT).as_posix(),
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "size_bytes": str(target.stat().st_size),
        "sha256": digest(target),
        "license": "GEO public data; source terms apply",
        "notes": args.notes,
    }
    update_manifest(row)
    print(f"{status}: {target} ({row['size_bytes']} bytes, sha256={row['sha256']})")


if __name__ == "__main__":
    main()
