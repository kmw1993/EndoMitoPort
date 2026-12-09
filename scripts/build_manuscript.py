#!/usr/bin/env python3

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript"

front = (MANUSCRIPT / "front-and-back-matter.md").read_text(encoding="utf-8")
methods = (MANUSCRIPT / "Methods-draft.md").read_text(encoding="utf-8")
results = (MANUSCRIPT / "Results-draft.md").read_text(encoding="utf-8")
references = (MANUSCRIPT / "references.md").read_text(encoding="utf-8")

marker = "## Discussion"
before_discussion, after_discussion = front.split(marker, 1)
placeholder = (
    "## References\n\n"
    "The numbered reference list is provided in `manuscript/references.md` and appended to the complete manuscript deliverables.\n\n"
)
if placeholder not in after_discussion:
    raise RuntimeError("Reference placeholder not found in front-and-back matter")
after_discussion = after_discussion.replace(placeholder, references.strip() + "\n\n")

full = (
    before_discussion.rstrip()
    + "\n\n"
    + methods.strip()
    + "\n\n"
    + results.strip()
    + "\n\n"
    + marker
    + after_discussion
)
output = MANUSCRIPT / "full-manuscript-draft.md"
output.write_text(full, encoding="utf-8")
print(f"Wrote {output.relative_to(ROOT)}: {len(full)} characters, {full.count('doi:')} references")
