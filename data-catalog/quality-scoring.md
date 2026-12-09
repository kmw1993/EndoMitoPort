# Dataset quality and suitability scoring v1.0.0

Score before assigning a cohort role. Maximum 20 points.

- Human primary tissue: 0 or 2.
- Donor count: 0 for <3; 1 for 3-4; 2 for 5-9; 3 for >=10.
- Case/control or paired pathological-region definition: 0-2.
- Raw counts or processed count matrix accessible: 0-2.
- Donor-level metadata accessible: 0-2.
- Disease not completely confounded with batch/platform: 0-2.
- Endothelial representation: 0 unknown/insufficient; 1 usable; 2 strong.
- Region or clinical phenotype metadata: 0-2.
- Supports donor-level inference: 0-2.
- Independent replication value: 0-1.

Role guidance:

- 16-20: primary discovery or high-priority external validation.
- 12-15: validation/reference; limitations must be modeled.
- 8-11: supportive or exploratory only.
- <8: exclude from state discovery; retain in exclusions or ancillary resources.

Hard exclusions override score: no donor identity, fewer than three biological donors in the relevant comparison, cell line/culture as primary discovery material, no retrievable expression matrix, or complete disease-batch confounding that cannot be separated.

Cultured endothelial perturbation datasets are scored separately for perturbation relevance and never promoted into primary tissue state discovery.
