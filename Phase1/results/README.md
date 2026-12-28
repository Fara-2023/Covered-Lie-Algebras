# Covered Lie Algebras — GAP computational companion, phase 1

**Research companion:** *Covered Lie Algebras*. Phase 1, version 0.1.0. The manuscript is not distributed with this repository.

## Scope and scientific interpretation

The program computes the minimum dimension of a **proper Lie subalgebra** whose union of images under the full group of linear Lie algebra automorphisms is the entire ambient Lie algebra. It does not use the theoretical predictions as search inputs. A finite-field computation is a proof by exhaustive enumeration for the particular input, not a proof of the arbitrary-field theorem. No isomorphism catalog or assumed automorphism group is used.

Phase 1 supports explicit structure constants over **prime fields GF(p)** (not extension fields GF(p^m), m>1). The default vector-space budget is p^n <= 128; the search-node and per-dimension subspace budgets are 2,000,000 and 100,000. These bounds can reject larger inputs even within the vector budget. The shipped cases use p=2,3, n=0..6. A timed-out or failed computation is never reported as infinite covering dimension.

## Getting started

1. Install Python 3.10+ and GAP. On Debian/Ubuntu: `sudo apt install gap`; other platforms can use a regular GAP installation. No optional GAP packages are needed by these algorithms. For notebooks, run `python -m pip install -r requirements-notebooks.txt`.
2. From the project root, run `bash setup_gap.sh`. If GAP is not on PATH, set `GAP_CMD` to a command with root flags, e.g. `export GAP_CMD='gap -l /path/to/gap'`. This project does not install packages automatically.
3. For the complete experiment independently of Jupyter: `python python/run.py`. Run an individual input with `python python/run.py --case H1_F2`. The CLI creates results/summary.csv, results/summary.json and results/results.zip. To force recomputation add `--force`.
4. Launch Jupyter from the project root, open `00_Run_All.ipynb` and run all cells. This executes the five notebooks in order and packages their results in `Covered_Lie_Algebras_GAP_Results.zip`. Alternatively `python python/master.py`. To run a single notebook start it in its folder (or the project root).
5. On restricted machines that cannot start a Jupyter kernel, use `CLA_NOTEBOOK_MODE=script python python/execute_cells.py 00_Run_All.ipynb 00_Run_All_executed.ipynb` (or `CLA_NOTEBOOK_MODE=script python python/master.py`). The fallback executes plain Python code cells in fresh processes, records outputs in notebooks, and explicitly identifies the backend. It does not claim to use a Jupyter kernel. IPython display is optional for the CLI but required by the master notebook's display cell.
6. For an explicit Python-only exploratory run, use `python python/run.py --allow-python-only`. Such results are marked PYTHON_ONLY unless GAP actually runs. The master requires both engines and refuses to package a failed or single-engine run.

## Five notebooks and master

| Notebook | Purpose |
|---|---|
| 01_setup | Environment checks and setup log |
| 02_automorphisms | Abelian and Heisenberg tests, faithful full automorphism groups |
| 03_subalgebra_orbits | Orbit partitions, positive and negative cases |
| 04_main_results | Class-three free Lie algebra and direct sum of two Heisenberg Lie algebras |
| 05_regression | Zero/one-dimensional cases, Gaussian counts, invalid inputs, budget and basis reorder checks |
| 00_Run_All | Sequential run, aggregate CSV/JSON, final results ZIP |

Each experiment folder contains its own input-generation log, executed notebook, and its results. Each case has a reproducible `run.g` driver (execute from the project root), GAP output and log, full permutations in GAP/Python JSON, orbit CSV, and checkpoint. The setup folder provides only environment results, not fictitious algebra calculations.

## Exact algorithms and completeness certificate

* Alternating bracket is defined by the specified basis structure constants. Verify Jacobi on all distinct basis triples (alternation makes repeated-index cases automatic, also in characteristic 2).
* Aut enumeration: recursively choose images of successive basis vectors outside the span of earlier images. If the input table proves e_k = a[e_i,e_j] with i,j<k, force its image using the same identity. Check every bracket identity supported on assigned columns and every basis bracket at completion. Every automorphism follows a branch because its basis images are independent and satisfy these identities; conversely every retained map is invertible and bracket-preserving. This is exhaustive, not random sampling. Both engines use these mathematically justified pruning conditions; the Python oracle additionally enumerates **all of GL(n,p) without bracket pruning** when |GL| <= 100,000. This supplementary check is not performed on larger GL groups.
* GAP constructs the permutation group on all ambient vectors (faithful action), greedily adds generators and verifies the generated group's order equals the exact enumeration size. Python independently closes a generating list under multiplication and checks equality with the set of all enumerated permutations. The runner compares the **entire permutation sets**, not just orders.
* GAP enumerates unique RREF matrices using pivot columns and all permitted free entries. Python uses iterative spans obtained by adjoining vectors, a different exhaustive method. Both retain spaces whose basis brackets stay in the space, sufficient by bilinearity.
* GAP uses permutation-group orbits on sets; Python computes each set orbit directly by all automorphisms. A candidate covers precisely when the union of its orbit's subspaces is the ambient set; both engines independently test equivalent intersection with every vector orbit. The full space is explicitly excluded. All subalgebra orbits are counted, including non-covering ones, the zero space, and the ambient space. The runner compares their canonical representatives, dimensions, orbit sizes, union sizes and coverage booleans. The minimum is taken from the computed proper covering orbits.
* A basis is encoded by zero-based indices in cases.py. Vector IDs are zero-based lexicographic coordinate tuples in exported data; GAP internal IDs are one-based. JSON `mu:null` means no proper covering subalgebra **only** on a completed exact run; CSV uses infinity. Missing or failed values are blank, never infinity.
* Structural checks on Python full-group results: class bound A(ii); upper/lower series coincidence and factor line transitivity A(v) where equality holds; class-two equality condition A(vi), including abelian minimum covers; separate center and central-quotient orbit tests for B on all subalgebra orbit representatives. B is checked here via actual induced full-group actions, not yet via an independently enumerated P_beta.

## Checkpoints and failure handling

Case checkpoint fingerprint hashes the case, GAP version, Python and GAP algorithm source, case list, and runner. Completed PASS results are reused only after SHA-256 verification of every recorded output. `--force` recomputes. A bad checkpoint or failed case is not accepted as a cache hit. This is case-level resumption; interrupted cases restart from the beginning. Never interpret a failure as a counterexample. The notebook master stops on failures and deletes any preceding combined ZIP before starting a fresh run. Individual case JSONs contain all automorphisms; for the 6-dimensional example they are sizeable.

## Coverage of manuscript

| Result | Phase-one status |
|---|---|
| A(ii), A(v), A(vi) | Finite-input checks of class, equality, characteristic central series, line transitivity and class-two criterion |
| B | Verified on selected class-two inputs using induced actions; independent P_beta solver planned |
| C(i),(ii) | Heisenberg H(1), H(1)+A(1); not all n,r |
| C(iii),(iv) | f_(2,2)=H(1); general free-family algorithm planned |
| D(ii), E(i) | f_(2,3) over GF(2), and a negative filiform case |
| D(i),(iii) | General higher-class bound and f_(2,4) not implemented as phase-one experiments |
| E(ii)–(v) | Ten-dimensional restriction-of-scalars computation planned, not tested |
| F | Characteristic-zero/real classification not tested by finite-field examples |
| G,H | Cohomology, Schur covers, capability and tau bounds planned |
| Direct sum example in Section 4 | Exact independent computation for H(1)+H(1) over GF(2) |

Finite-field experiments cannot settle imperfect-field discriminant behavior or real/complex hypotheses. The outputs are companion evidence, not a substitute for the manuscript proofs.

## Portable execution

Open `CLA_Phase1_Run_All.ipynb` in Jupyter and select Run All. The embedded source archive is verified before extraction. GAP must be installed separately. The launcher collects raw DAT files, logs, CSV/JSON data, checkpoints and executed notebooks in a timestamped ZIP. For editable source development use `00_Run_All.ipynb` instead.

## Citation and reuse

See `CITATION.cff`. No reuse license has been selected by the rights holder; public visibility does not grant a license.
