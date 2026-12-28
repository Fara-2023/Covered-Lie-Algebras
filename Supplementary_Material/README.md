# Covered Lie Algebras — unified computational core

This supplement consolidates the mathematical Python routines of the three archived
computational phases. The original datasets, notebooks, GAP code, and recorded
execution logs remain the authoritative provenance for the article's 22 tables.
The public repository is https://github.com/Fara-2023/Covered-Lie-Algebras.

## Usage

Python 3.10 or later; no third-party Python package is required.

    python CLA_Unified_Core.py --out results
    python CLA_Unified_Core.py --phase 2 --out schur_results

For the independent GAP engine, retain the included gap/exact.g:

    python CLA_Unified_Core.py --gap --out gap_comparison

Set GAP_CMD to the installed GAP executable if automatic discovery is insufficient.
The optional GAP branch verifies the exact enumerations; homology, large rank
constructions, and multiplier actions use Python, as in the original phases.

The program records per-case JSON, completion status, error logs on failure, and
CSV/JSON summaries. It is a mathematical core, not a replacement for the original
notebook launchers or their resumable checkpoint infrastructure.

## Scope and validation

All 23 jobs (12 exact examples, five Schur-extension cases, and six scoped
structural tasks) completed in the Python-only regression run. The new results
were compared against 56 archived complete orbit catalogs (GAP and Python
records, including repeated inputs) and 11 archived structural/module summaries.
The comparisons preserve full automorphism permutations, orbit representatives,
orbit sizes, union sizes, proper covering flags, and numeric summary data.
See validation/compare.log and validation/run.log.

GAP was not installed in the revision environment; no fresh GAP run is claimed.
The optional GAP invocation retains the archived engine and version-probe syntax.
A resource-limit exception or failed task is not an infinite covering dimension.
The code is restricted to the original small prime-field cases for exhaustive
enumeration. The restriction-of-scalars calculations verify structural identities;
their covering dimension is a theoretical deduction, not an exhaustive search.

To reproduce the comparison with the original archive:

    python compare_archives.py /path/to/Covered_Lie_Algebras_GitHub_Complete.zip results

The supplied validation results were generated before a final non-semantic line
formatting change and the addition of the optional GAP version probe.

## Supplementary material for the article

Author: Farangis Johari.

Article: Covered Lie algebras: coverings of Lie algebras by automorphic images of a proper subalgebra.

`Supplementary_Material.pdf` and `Supplementary_Material.tex` provide the mathematical explanation, tables and code listing. The `results/` directory contains the archived Python outputs, including CSV and JSON files; `validation/` contains recorded run and comparison logs. No new run was performed when packaging this supplement. The main manuscript is not included.
