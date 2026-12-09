#!/usr/bin/env python3

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript" / "submission-manuscript.md"
REPORT = ROOT / "results" / "delivery" / "reference-validation.json"

text = MANUSCRIPT.read_text(encoding="utf-8")
article = text[: text.index("# References")]
references = text[text.index("# References") : text.index("# Figures")]


def expand_group(group: str) -> list[int]:
    numbers = []
    for part in group.replace("—", "–").split(","):
        part = part.strip()
        if not part:
            continue
        if "–" in part:
            start, end = [int(value.strip()) for value in part.split("–", 1)]
            numbers.extend(range(start, end + 1))
        elif "-" in part:
            start, end = [int(value.strip()) for value in part.split("-", 1)]
            numbers.extend(range(start, end + 1))
        else:
            numbers.append(int(part))
    return numbers


citation_pattern = re.compile(r"\[([0-9][0-9,\s–—-]*)\]")
groups = [(match.group(0), expand_group(match.group(1)), match.start()) for match in citation_pattern.finditer(article)]
all_cited = [number for _, numbers, _ in groups for number in numbers]
first_seen = []
for number in all_cited:
    if number not in first_seen:
        first_seen.append(number)

reference_numbers = [int(value) for value in re.findall(r"^(\d+)\. ", references, re.M)]
expected = list(range(1, len(reference_numbers) + 1))

sentences = re.split(r"(?<=[.!?])\s+", article.replace("e.g.", "eg").replace("i.e.", "ie"))
limit_violations = []
for sentence in sentences:
    cited = [number for match in citation_pattern.finditer(sentence) for number in expand_group(match.group(1))]
    if len(set(cited)) > 4:
        limit_violations.append({"citation_count": len(set(cited)), "citations": sorted(set(cited)), "sentence": sentence.strip()})

checks = {
    "reference_count_is_50": len(reference_numbers) == 50,
    "reference_numbers_are_contiguous": reference_numbers == expected,
    "first_appearance_is_sequential": first_seen == expected,
    "all_references_are_cited": sorted(set(all_cited)) == expected,
    "no_unknown_citations": all(1 <= number <= len(reference_numbers) for number in all_cited),
    "maximum_four_references_per_sentence": not limit_violations,
    "introduction_contains_citations": bool(citation_pattern.search(article[article.index("## Introduction") :])),
}
report = {
    "status": "passed" if all(checks.values()) else "failed",
    "reference_count": len(reference_numbers),
    "citation_group_count": len(groups),
    "first_appearance": first_seen,
    "checks": checks,
    "sentence_limit_violations": limit_violations,
}
REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(report, ensure_ascii=False, indent=2))
raise SystemExit(0 if report["status"] == "passed" else 1)
