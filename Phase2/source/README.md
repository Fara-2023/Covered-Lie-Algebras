# Covered Lie Algebras — Phase 2 (v0.2.3)

Exact finite-field experiments for Theorems G and H (Schur covers and capability) in the accompanying mathematical study. The manuscript is not modified by this package.

## Running on Jupyter / SSH

Open `CLA_Phase2_Run_All_Revised_v4.ipynb` with a Python kernel and select **Run All**. The standalone notebook contains the entire source package and extracts it into `CLA_Phase2_Work_v4`. It first runs the offline regression suite, then detects and probes GAP and executes the five exact cases. No packages are installed automatically. GAP 4.16.1 was used for the archived data. An existing GAP executable on PATH, the environment variable `GAP_CMD`, or a GAP installation under the home directory in an Anaconda/Miniconda `gap-env` is detected. Set `GAP_COMMAND` in the configuration cell only to override detection. Set `FORCE_RECOMPUTE = True` to ignore cached results.

The last cell writes a timestamped ZIP next to the notebook, with launch logs, archived replay results, live results (if available), CSV, JSON, DAT, GAP drivers, raw output and hashed checkpoints. If regression, setup or live execution fails, the archive is labeled FAILED, and the notebook raises an error after packaging the diagnostics. An offline replay is never marked as a live PASS.

## Running from a terminal

From the extracted repository root:

```sh
python tests/replay.py
python python/phase2.py --force
```

For a Python-only computation, explicitly use `python python/phase2.py --python-only --force`. The status will be PYTHON_ONLY. To package a complete run automatically, use the master notebook.

## Scope and methods

Five explicit central extensions are certified as Schur covers by centrality, stem inclusion and Chevalley–Eilenberg H2 dimension. The exterior center is computed independently using wedge products modulo the image of d3. All automorphisms and subalgebra orbits are enumerated with the Phase 1 engines; lifting and kernel module invariants are checked. The GAP engine independently verifies automorphism enumeration and covering orbits, not the homology computation. H(ii) non-capable quotient bounds and general cover construction are not implemented. Theorem F and extension fields are deferred. These finite examples are not general proofs.

The Phase 2 v0.2.0 error was comparison of orbit lists in enumeration order. The corrected comparison sorts complete orbit signatures (dimension, representative, orbit size, union size, covering flag), retaining multiplicity. No mathematical assertion was removed. The regression suite checks archived GAP output against fresh Python results, executes the existing mathematical checks for every case, and requires rejection of intentionally corrupted records. See VALIDATION.md and the provenance manifest under tests/fixtures.

## Publication

Source, notebooks, validation fixtures and small reference tables are included. Fresh local results are ignored by Git. No license or DOI is asserted; public release and licensing require author approval. No user-specific absolute paths are embedded in the distributed code.

## V4 GAP launch correction

All three entry points send the same raw GAP probe string, preserving a literal backslash followed by n. The author confirmed that this exact command returns GAP_VERSION=4.16.1 on the SSH server. Probe return code, stdout, stderr and argv are recorded in gap_probe.json. Run tests/probe_arguments.py to inspect actual subprocess argument transmission with a recorder, not a GAP emulator.
