# Validation — Phase 2 v0.2.3

- Fresh Python-only calculation: all five cases completed all applicable assertions.
- Archived GAP replay: ten complete comparisons passed, using GAP 4.16.1 output provided by the author. Eight outputs are from the failed Phase 2 archive; four of these had an enumeration-order mismatch under the old comparison. The other two outputs are from the successful Phase 1 archive, covering the same field and bracket table (coefficients normalized modulo the characteristic).
- All five Phase 2 mathematical assertion paths were exercised with replayed output. The test replaces only the GAP execution boundary with archived data, not the mathematics or comparison function.
- Seventy negative controls (seven mutations for each of ten datasets) were rejected: dimension, representative, orbit size, union size, covering flag, missing record and duplicate record. Reversing record order was accepted for every dataset.
- Fixtures contain the original numeric output and completion marker. The manifest records input specifications, source archive and path, bracket coefficients and SHA-256 checksums.
- Fresh GAP execution of the revised version is not validated in the build environment (GAP is unavailable). A new live run on the author's SSH server is required to obtain a live PASS. Replay results are labeled REPLAY_PASS; reference Python runs are labeled PYTHON_ONLY. Neither is a substitute for a fresh dual-engine run.

See replay_results/summary.json, replay_results/comparisons.csv and replay_results/mathematical_assertions.csv for machine-readable evidence. These computations do not prove the theorems over arbitrary fields.

### V4 launch validation

The author ran the exact corrected probe on GAP 4.16.1 and reported return code 0, stdout GAP_VERSION=4.16.1 followed by a newline, and empty stderr. Local subprocess-argument regression tests exercise all three entry points using a recorder. These tests do not execute GAP mathematics. A full fresh live V4 run is still required.

Local V4 checks completed: all three actual subprocess argument captures passed, all 10 archived comparisons and 70 negative controls passed, and all five fresh Python-only cases passed. A standalone launch test using an explicitly non-GAP recorder returned a version marker at both launch probes, intentionally failed every calculation driver, and produced a FAILED ZIP with both probe logs. No live mathematical result was fabricated or accepted.
