# Covered Lie Algebras — computational reproducibility package

Companion to the research of Farangis Johari. This repository contains the three GAP/Python computational phases, their historical successful outputs, and the latest standalone computational companion (35 tables). All original mathematical assertions and phase algorithms are retained.

## Reproduce the computations

1. Install Python 3.10+ and GAP (the archived runs used GAP 4.16.1).
2. In the extracted repository root, install the Python dependencies: `python -m pip install -r requirements.txt`.
3. Open `00_Run_All_Three_Phases.ipynb` in Jupyter and run all cells. Specify the path to GAP in the configuration cell if it is not detected automatically.
4. A new `runs/CLA_All_Phases_.../` directory and corresponding ZIP contain the three phase outputs, executed notebooks, logs and status. The notebook links to the resulting ZIP.

Command-line alternative: `python run_all.py --gap /path/to/gap` (omit the option if GAP is on PATH). Individual phases can be executed with their own `Run_All_Public.ipynb` from their respective directories. The master runner starts fresh; individual launchers may support checkpoints.

## Contents

- `Phase1/`: exact finite-field automorphism and subalgebra orbit enumeration; 12 archived cases marked PASS.
- `Phase2/`: Schur covers, multiplier actions, capability, lifting, and archived regression tests; 5 archived live cases marked PASS.
- `Phase3/`: six additional scoped computational tasks, marked COMPLETED_SCOPED in the archived run.
- Each phase contains source, launchers, archived results, original source ZIP, and the untouched successful results ZIP in `archives/`.
- `papers/`: latest computational companion, LaTeX and PDF, with 35 tables.
- `archived_large_files.json`: index of large extracted results stored only in the original results archives to avoid redundant large Git files. Run `python restore_archived_results.py` to reconstruct those files with verified hashes.
- `SHA256SUMS.txt`: integrity manifest for the distributed files.

## Reproducibility and scope

The three archived runs are historical computational evidence, not proofs of general theorems over arbitrary fields. The new master launcher and public launchers have not been executed end-to-end with GAP in the packaging environment. The archives, checksums, notebook syntax, and restored large-file equivalence were checked during packaging. The original archives and historical notebooks can retain local paths and run metadata; review those before public release. No software license has been selected; the author should choose licensing terms before public reuse.

The theoretical manuscript is not included. This package is for computational reproduction and the separate computational companion.
