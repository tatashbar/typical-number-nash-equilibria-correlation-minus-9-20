# Reproducing the calculations at correlation -9/20

Run the following commands from the top folder of the repository. No network requests are needed for the calculations. The input arrays, quadrature tables, interval headers and programs are all supplied here.

~~~bash
python3 -I -B code/check_records.py
OMP_NUM_THREADS=4 bash replay.sh full
~~~

The first command checks the recorded data. The second verifies the SHA-256 manifest and then regenerates the lower and upper calculations, including the root refinement, and compares outputs. The shell driver stops on an arithmetic test failure, a failed program or a discrepancy in a required reference file. It prints a fresh directory where the new numerical records are kept. The distributed calculation files remain unchanged. Complete runs take several minutes on the reference machine. The path and timing can vary.

## Software and arithmetic

The reference run used Linux x86-64, Bash, GNU utilities, GCC 14.2 with C++17 and OpenMP, GMP development headers including gmpxx.h, CPython 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The two Python package versions are pinned in requirements.txt. Install them in a separate virtual environment if necessary. The records check uses only the Python standard library, version 3.10 or later.

Use round-to-nearest binary64, gradual underflow, correctly rounded elementary arithmetic and square roots, and conventional binary64 dot products. Preserve all compiler settings, in particular no fast math and no floating-point contraction in C++. Keep assertions enabled. Two programs have further needs: code/lower/integrate.cpp needs GMP (development headers including gmpxx.h), and code/moments/table.cpp needs a long double with at least 64 significand bits, as with GCC on x86-64 Linux (it refuses to compile otherwise). A rerun on Windows 11 with Microsoft Visual C++ 2022 reproduced every other record; these two programs were not rerun there. bash replay.sh quick and bash replay.sh barrier need neither. The byte comparisons were tested with exactly 64 significand bits. The paper gives the additional error bounds and the hypotheses on each arithmetic routine. Other platforms can give different last digits. On other platforms the allowance column E of results/ledger.txt can differ in its last digits; the replay then compares the margin column m exactly and re-checks every margin. All byte comparisons of text outputs ignore CR line ends, which Python on Windows writes. If the driver reports different transcripts or tables, investigate the differences in the retained output directory before using the reproduced result.

## Selecting a calculation

| Command | Checks performed |
|---|---|
| python3 -I -B code/check_records.py | Stationary enclosure, all integral and budget indices, the worst retained lower pair, the root and moment table labels, both stationary inputs and the full moving-boundary ledger. |
| python3 -I -B code/check_records.py --companion [FOLDER] | Also compares the root and covariance inputs to the beginning of results/dual/dual_intervals.txt in a checkout of the public package of "Payoff Correlation and the Typical Number of Nash Equilibria" (version 1.2, repository payoff-correlation-typical-number-nash-equilibria); FOLDER defaults to that repository beside this one. |
| bash replay.sh lower | Reintegrates the Gaussian fields and the stationary value. Recomputes all lower bounds on the negative margins by two maximization algorithms and assembles every budget. |
| bash replay.sh upper | Rebuilds all upper comparison checks, including localization, derivative bounds, moment integration, both endpoint inclusions and the continuous boundary. |
| bash replay.sh barrier | Uses the supplied moment tables. Checks both endpoint inclusions and verifies the proposed polynomial witnesses by two integer algorithms. |
| bash replay.sh quick | Recomputes the lower maximization from saved integral enclosures and runs the barrier test with saved moment tables. |
| bash replay.sh full | Runs lower and upper with fresh integrations. This is the default. |
| bash code/regenerate.sh | Optional search reproduction. Reconstructs the knot table and all sphere proposals from their specified design inputs, checks them and compares their numerical arrays. |

The direct numerical proof uses arbitrary certified trial data, so regeneration of the search is separate. Different libraries may find different valid trial matrices. A changed knot table requires rechecking both endpoint inclusions as well as every intervening cell.

## Lower calculation

The lower files are in code/lower and results/lower. Node indices start at zero and increase in the transformed overlap coordinate. The seven central nodes form the deleted square. The mesh and ordered pairs are rebuilt from rational numbers.

| Calculation | Programs | Reference data |
|---|---|---|
| Mesh coverage and scalar allowances | grid/gridcheck.py | gridcheck.log |
| Contours and integrand growth | strip.cpp, common.h | strip.log, strip0.csv, strip1.csv |
| Stationary integral, support share and root sensitivity | value.cpp | value.log |
| Directed slope bounds on the Gaussian fields | integrate.cpp, diagonal.h, common.h, grid/sparse24.tsv | integrals.csv, integrate.log |
| Rational piecewise quadratic maximum | maximize.py | vertices.csv, maximize.log |
| Independent enumeration of edges and synthetic tests | stress.py | stress.log |
| Explicit common and exterior charges | budget.py | budget.csv, budget.log |

The 118 nodes give 13,875 directed integrals and 6,993 retained unordered pairs. Each integral record lists the base term and the retained slope costs. A blank cost means that slope was omitted. The central slope D20 is always zero. Both orientations are used. For equal indices the supplied slope lists are combined. The proof uses the retained lists only as proposed tests.

The column Wupper is the upper bound before the final allowance 1e-10. The slack margin_after_tail equals minus Wupper minus that allowance. All slacks must be positive. The least slack occurs at (42,39) and equals 0.000003150597563066121453. Entries in budget.csv explaining charges already included in the enclosure should not be added again.

The optional command bash code/lower/grid/diagnostics.sh repeats the exploratory quadrature and slope selection in a fresh temporary directory. These ordinary floating-point estimates have no role in acceptance.

## Upper calculation

| Calculation | Source | Reference data |
|---|---|---|
| Supporting lines for active entropy | code/scalar/check.py | results/scalar.log |
| Inactive ranges and one-side trial | code/finite/certify.cpp | results/finite.log |
| Rational regression checks on tree identities | code/finite/identity.py | results/identity.log |
| Initial ellipsoid and secant bounds | code/local/reduced.cpp, project.cpp, metric.py | code/local/run.log, transfer.log |
| Uniform contraction | code/path/path.py | code/path/path.log |
| Strengthened stationary comparison | code/dual/gen.py, matrices.py, tower.cpp | results/dual.log |
| Auxiliary covariance and fourth moment check in the reference metric | code/ball/generate.py, moment.cpp | results/ball.log |
| Scalar ray derivatives | code/gauge/ray.cpp | code/gauge/ray.log |
| Refined stationary box and integration | code/moments/table.cpp | code/moments/cert.log, table.txt, sixth.txt |
| Entry and terminal comparisons | code/local/ends.py, code/barrier/knots.npy | code/local/ends.log |
| Moving polynomial bounds | code/barrier/tube.py, certify.py, verify.py, independent.py | results/ledger.txt, barrier.log |

The regression tests in code/finite/identity.py and code/local/sanity.cpp check algebra and differentiation on selected values. The interval enclosures are performed by the other programs. The auxiliary reference-metric check is included to make the original normalization verifiable independently of the strengthened comparison.

The raw moment tree uses 1,121,123 leaves. The projected estimates use 4,096 matrix comparisons per metric. The scalar ray derivative test covers 524,288 closed intervals. The moment tables contain 4,060 fourth-order and 1,260 sixth-order enclosures. The two additional independent standard Gaussian coordinates are integrated by their exact moments.

The file code/barrier/knots.npy holds the 33 exact binary64 knots. The numerical design in design.py uses the proposed initial trial in seed.npy and the pilot quadratic form in quadratic.npy. The interpolation is piecewise affine. Each of 128 closed cells has four corner tests and two signs for the linear coefficient enclosure. The uniform remainder allowance covers the interior of the cell. The six columns in results/ledger.txt are cell, corner, sign, certified margin before the allowance, allowance and remaining margin. The minimum remaining margin exceeds 0.00000517.

The file code/barrier/proof.npz stores arrays a, B and m for the 1,024 polynomial witnesses. The first integer check verifies each polynomial with explicit fixed-point range and residual bounds. The second expands the squares using unbounded Python integers and checks a strict margin of 0.000005 by a rational square comparison. Both checks use the same interval tensors. Regeneration of these arrays on the reference platform is documented in results/regenerate.log.

## Interpretation

The full numerical run on the reference platform is recorded in results/full.log (with results/quick.log and results/regenerate.log for the other two drivers); these transcripts were made before the program check_records.py and the comparison of the ledger margins received their present names and form. The archived inputs concern the stationary root and covariance at correlation −9/20. The optional cross-check with the payoff-correlation package verifies the identity of these inputs. The existence of the root (computer assisted in the payoff-correlation text), the probabilistic transfers and the inequalities connecting the component calculations require the mathematical arguments stated or cited in the paper. No inference about uniform convergence at all correlations follows from a replay of this fixed-parameter proof.

### Regenerating the shared inputs

The seven lines of code/lower/anchor.txt and the 85 lines of code/local/r2_anchor.txt are the two prefixes of the covariance table results/dual/dual_intervals.txt of the public package of "Payoff Correlation and the Typical Number of Nash Equilibria" (version 1.2). To rebuild the inputs behind the comparison, use that package's documented toolchain, including GNU MPFR. With a checkout of it beside this repository, run the following commands from the top folder of this repository.

~~~bash
(cd ../payoff-correlation-typical-number-nash-equilibria && bash replay.sh local && bash replay.sh branch && bash replay.sh dual)
python3 -I -B code/check_records.py --companion
~~~

Each target of that replay checks the newly computed quantities against that package's records. The final command compares the archived input shared by the two packages. The full numerical replay of this paper also works in a directory by itself using its own copies of the inputs.
