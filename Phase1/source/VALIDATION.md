# Validation record — phase 1

Tested with GAP 4.12.1 and Python 3.12.16. GAP was run from a locally extracted Debian package with GAPDoc; the distribution itself is not bundled. Both independent enumeration backends were executed. All 12 input cases passed agreement of exact automorphism permutation sets, subspace counts by dimension, subalgebra counts, vector orbit lengths, every subalgebra orbit representative/size/coverage, and minimum covering dimension. Ten cases additionally passed unpruned GL enumeration. The larger two use the complete certified-pruning search and independent backend agreement instead.

The five regression tests passed; checkpoint reuse and automatic recomputation after output corruption were also tested. All notebooks pass nbformat validation. The environment prohibited Jupyter kernel sockets (TCP and IPC), so all six notebooks' actual code cells were executed using the explicitly identified plain-Python fallback, with captured outputs. Standard nbclient-based execution is implemented, but has **not** been successfully tested here. This is not reported as Jupyter-kernel success. Source and result ZIPs were validated for integrity.

Results interpretation: finite, completed calculations only; `infinity` denotes nonexistence of a proper covering subalgebra. See aggregate/summary.csv for the exact per-case values and aggregate/summary.json for structural checks.

The manuscript was not modified during the original experiments and is not included here. This record describes the original phase-one runs, not a fresh execution of the public packaging.
