#!/usr/bin/env python3

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(command):
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description="Reproduce validated benchmark deliverables from existing processed inputs.")
    parser.add_argument("--with-analyses", action="store_true", help="Rerun the stage-4 reliability and stage-5 unsupervised analyses before plotting.")
    args = parser.parse_args()

    if args.with_analyses:
        run(["Rscript", "scripts/benchmark_module_reliability.R"])
        run(["Rscript", "scripts/benchmark_unsupervised_models.R"])

    run([sys.executable, "scripts/build_manuscript.py"])
    run([sys.executable, "scripts/build_submission_manuscript.py"])

    for script in [
        "scripts/plot_portability_benchmark.R",
        "scripts/plot_module_reliability.R",
        "scripts/plot_unsupervised_model_benchmark.R",
    ]:
        run(["Rscript", script])

    run(["Rscript", "scripts/render_study_flow_png.R"])
    run([sys.executable, "scripts/build_submission_docx.py"])
    run([sys.executable, "scripts/validate_manuscript_numbers.py"])
    run([sys.executable, "scripts/validate_submission_manuscript.py"])
    run([sys.executable, "scripts/validate_benchmark_checkpoints.py"])
    run([sys.executable, "scripts/build_delivery_manifest.py"])
    print("Reproduction and validation completed successfully.")


if __name__ == "__main__":
    main()
