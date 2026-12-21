# The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.1, 18 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25370097 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25400961 . Version 1.0: https://doi.org/10.5281/zenodo.25370098

Changes in version 1.1: the abstract, the introduction and the reference list name the sixth text of the series, "The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games" (version 1.0), and cite the current versions of the other texts (Gaussian 1.5, finite-variance 1.3, payoff correlation 1.4, concentration 1.2). The statement numbers of the payoff-correlation text cited here remain those of its version 1.2. There is no change in the mathematics, the programs or the results.

## What this is

A paper (`paper/typical_number_nash_equilibria_correlation_minus_9_20.pdf`, with its LaTeX source `paper/typical_number_nash_equilibria_correlation_minus_9_20.tex`, one file with the reference list inside), the programs of its computer-assisted proof, the data they read and their saved records.

- `paper/`: the paper and its source.
- `code/`: the programs (Python 3, C++17) and the data they read, by part of the proof: `lower/` (Sections 3-5), `scalar/`, `finite/`, `local/`, `path/`, `dual/` (Sections 6-9), `gauge/`, `moments/`, `barrier/` (Sections 10-12), `ball/` (an auxiliary check), `check_records.py` (a check of the saved records).
- `results/`: the saved records and transcripts of the reference run.
- `replay.sh`, `code/replay_parts.sh`, `code/regenerate.sh`: the replay drivers. `build.sh`: the typesetting of the paper. `requirements.txt`: the pinned Python packages. `REPLICATION.md`: the detailed guide to the calculations and their arithmetic.

## What the paper proves

Consider an n x n bimatrix game whose cells are independent and whose two payoffs in each cell are standard Gaussian with correlation r. N_n(r) counts all pure and mixed Nash equilibria, L_n(r) = (1/n) log N_n(r), a_n(r) is the expectation of L_n(r), and r_0 = -9/20. Statement numbers are those of version 1.1 (the same as in version 1.0).

1. **Theorem 1.1 (typical growth of the total and support counts, computer assisted).** For every deterministic sequence r_n -> r_0, a_n(r_n) -> S and L_n(r_n) -> S almost surely and in every finite L^a, where S is the value of a stationary solution and .1981269210 < S < .1981269238. For every deterministic integer sequence k_n with k_n/n -> p, where .33469910 < p < .33469922, the number of equilibria with both supports of size k_n has the same exponent S along r_n, almost surely. At r_0, for each fixed tolerance, the proportion of equilibria whose support fraction differs from p, or either normalized tie from its stationary value, by that tolerance or more is exponentially small with probability tending to one; so the support share of a uniformly chosen equilibrium converges in probability to p.
2. **Theorem 5.4 (lower tail) and Corollary 5.5 (a band of support sizes), computer assisted.** At r_0 the count at support sizes k_n/n -> p exceeds e^{n(S - delta)} with probability tending to one; the band version holds uniformly near r_0. They rest on Theorem 5.3, a finite certificate of 6,993 unordered tests, and on public results of the payoff-correlation text (version 1.2).
3. **Theorem 2.1 (global upper comparison, computer assisted).** At r_0 the supremum of the tower objective over the entire feasible class of pairs of conditional laws, unequal laws on the two sides allowed, is S, attained by the stationary pair; up to null sets, any pair with value at least S is that pair. The proof moves the Gaussian observations of one fixed competitor continuously (Section 6), localizes it in an ellipsoid (Sections 7 and 9), excludes contact with the moving boundary by 1,024 polynomial tests on 128 closed cells (Proposition 12.1) and ends with a strict local comparison (Theorem 8.1).
4. **Theorem 14.1 (computer assisted).** There is an open interval of correlations about r_0 on which the identification holds: at each r there, a_n(r) -> S(r), the count at support sizes k_n/n -> p(r) has exponent S(r) with probability tending to one, and L_n(r_n) -> S(r) almost surely for every deterministic r_n -> r; S is increasing and strictly concave there. *The proof gives no numerical length of this interval.*

*Status.* Every statement above rests on computer-assisted results: the certificates in this repository and, as inputs, computer-assisted results of version 1.2 of "Payoff Correlation and the Typical Number of Nash Equilibria" (its Theorem 82, Propositions 84, 85, 109 and 110, Lemma 106, Theorem 107 and Section 50.1), together with further results of that text (Theorems 18 and 95, Corollary 20, Propositions 86, 87, 96 and 97; Proposition 87 uses its computer-assisted Theorem 82, and Theorem 14.1 uses Propositions 87, 96 and 97 at correlations near r_0 through that theorem) and of the concentration text (Theorems 1.1 and 1.2, proved there without computer assistance). The section "How this work was carried out" of the paper classifies every numbered statement. A numerical evaluation of the replica-symmetric saddle-point equations of Berg (2000) at r_0 agrees with S and p to the digits computed, so Theorem 1.1 confirms that prediction at r_0; this evaluation is not part of any proof.

## What is not proved

- The typical rate at correlations outside r_0 and the open interval of Theorem 14.1; the length of that interval.
- The support-size statements along moving sequences r_n -> r for r other than r_0.
- Almost sure convergence of the support share at r_0: it is proved in probability.
- A simultaneous almost sure event over all sequences r_n: the almost sure statements hold for each prescribed sequence.
- Any formal (machine-checked) proof: the certificates are interval, rational and integer computations with error bounds proved in the paper, under the arithmetic assumptions stated there.

## Certificates

Each program below establishes an inequality that the proof uses, under the arithmetic assumptions of the paper (IEEE-754 binary64 with rounding to nearest, gradual underflow, correctly rounded operations and square roots, no floating-point contraction or reassociation in C++, assertions enabled; `code/moments/table.cpp` also needs a `long double` with at least 64 significand bits, as on x86-64 Linux with GCC). All of them read the root and covariance enclosures `code/local/r2_anchor.txt` (identical copies in `ball/`, `dual/`, `path/`, `moments/anchor.txt`; first seven lines in `lower/anchor.txt`), which are the first 85 lines of `results/dual/dual_intervals.txt` of the payoff-correlation package (version 1.2).

| Program | What it certifies | Paper | Record |
|---|---|---|---|
| `code/lower/grid/gridcheck.py` | the 118 nodes, 6,993 unordered pairs, coverage of the overlap domain and the scalar allowances (exact rationals) | Proposition 3.1 | `results/lower/gridcheck.log` |
| `code/lower/strip.cpp` | the error of the field quadrature rule on zero-free rectangles | Proposition 4.1 | `results/lower/strip.log`, `strip0.csv`, `strip1.csv` |
| `code/lower/value.cpp` | the enclosures of S and p | Proposition 5.2 | `results/lower/value.log` |
| `code/lower/integrate.cpp` (with `diagonal.h`, GMP) | upper bounds of the 13,875 integrals and 24,866 slope costs over the root box | Theorem 5.3 | `results/lower/integrals.csv`, `integrate.log` |
| `code/lower/maximize.py`, `stress.py`, `budget.py` | the exact maximization: every unordered pair has W <= -0.000003150697563066121453 < -1e-10, worst pair (42,39); an independent second maximization; the charges | Theorem 5.3 | `results/lower/vertices.csv`, `maximize.log`, `stress.log`, `budget.csv`, `budget.log` |
| `code/path/path.py` | the uniform contraction by the factor 0.95 along the path of observations | Proposition 6.1 | `code/path/path.log` |
| `code/scalar/check.py`, `code/finite/certify.cpp` | the supporting lines and the one-side trial below .20021299 (671,158 leaves) | Lemma 7.3 | `results/scalar.log`, `results/finite.log` |
| `code/local/reduced.cpp`, `project.cpp`, `metric.py` | the joint raw localization (1,121,123 leaves) and the entry ellipsoid (4,096 corners per metric) | Lemma 7.4, Proposition 7.5 | `code/local/run.log`, `code/local/transfer.log` |
| `code/dual/gen.py`, `matrices.py`, `tower.cpp` | the terminal comparison: F - S <= -.009 rho^2 for rho <= .025 | Theorem 8.1 | `results/dual.log` |
| `code/local/ends.py` with `code/barrier/knots.npy` | invertibility along the 33 knots and the two endpoint inclusions (exact rationals) | Section 9 | `code/local/ends.log` |
| `code/gauge/ray.cpp` | the derivative bounds of the scalar ray on 524,288 closed intervals | Lemma 10.2 | `code/gauge/ray.log` |
| `code/moments/table.cpp` | the refined root and the 4,060 quartic and 1,260 sextic moment enclosures | Section 10.4 | `code/moments/cert.log`, `table.txt`, `sixth.txt` |
| `code/barrier/tube.py`, `certify.py`, `verify.py`, `independent.py` with `proof.npz` | the 1,024 polynomial tests on 128 closed cells (four corners, two endpoints), by two integer checks; least margin 5.179e-6 at cell 127 | Proposition 12.1 | `results/ledger.txt`, `results/barrier.log` |

Not part of the proof: `code/finite/identity.py` and `code/local/sanity.cpp` (regression tests of formulas), `code/ball/` (an auxiliary check of the original normalization), `code/barrier/design.py`, `seed.npy`, `quadratic.npy`, `code/lower/grid/atlas.py`, `sparse.py`, `compare.py`, `diagnostics.sh` (the searches that proposed the knots, witnesses and slope lists; the certificates check whatever they proposed), `code/check_records.py` (a check of the saved records against the numbers quoted in the paper).

## Rerun

From the top folder of the repository (Bash, GNU coreutils, Python >= 3.10 with NumPy and SciPy as in `requirements.txt`; for the full replay also g++ with C++17 and OpenMP and the GMP development headers):

```bash
python3 -I -B code/check_records.py     # the saved records against the numbers in the paper (seconds)
bash replay.sh quick                    # Python parts: lower maximization from the saved integrals, endpoint inclusions, 1,024 boundary tests
OMP_NUM_THREADS=4 bash replay.sh full   # everything, including all C++ certificates and the moment tables
bash code/replay_parts.sh               # path contraction, ray derivatives, root and moment tables
```

`replay.sh` verifies the SHA-256 manifest, writes every new output into a new temporary directory and compares it with the saved record; it never overwrites the files of the repository. Other modes: `lower`, `upper`, `barrier` (see `REPLICATION.md`). Byte comparisons of text outputs ignore CR line ends (Python on Windows writes CR LF). On other platforms the allowance column of `results/ledger.txt` can differ in its last digits; the replay then requires the margin column to agree exactly and re-checks every margin. `code/regenerate.sh` repeats the optional witness search; its byte comparisons hold only on the reference platform.

**Reference run and times.** The saved records come from 64-bit Linux on x86-64 with GCC 14.2 (C++17, OpenMP), GMP, Python 3.12, NumPy 2.3.5 and SciPy 1.17.0; a full replay takes several minutes there. A rerun on Windows 11 with Microsoft Visual C++ 2022 (`/O2 /std:c++17 /fp:strict`) and Python 3.11 (NumPy 2.4.2) reproduced every record it could produce, up to CR line ends and the last digits of the ledger allowances: `strip.cpp` 13 s, `value.cpp` 1 s, `finite` 26 s, `local` 56 s, `dual` about 5 minutes, `ray.cpp` 4 s, the Python lower chain about 30 s, the boundary tests about 2.5 minutes on four processes. `integrate.cpp` (needs GMP) and `table.cpp` (needs the 64-bit `long double`; it refuses to compile without it) were not rerun there.

**Rebuild the PDF**: `bash build.sh` runs pdfLaTeX three times in a new directory and checks the log for undefined references and overfull boxes. It needs only standard packages (amsmath, amssymb, amsthm, booktabs, array, geometry, hyperref, lmodern); no bibliography program is needed.

## Related texts

- **The Typical Number of Nash Equilibria in Gaussian Bimatrix Games** (independent Gaussian payoffs, the case r = 0; computer-assisted proof of the typical rate): https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25341317 (all versions).
- **Finite-Variance Universality for the Typical Number of Nash Equilibria** (independent payoffs from a general law with finite variance): https://github.com/tatashbar/finite-variance-universality-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25362771 (all versions).
- **Payoff Correlation and the Typical Number of Nash Equilibria** (Gaussian payoffs correlated within each cell: the exponent of the mean, growth and separation, identification near zero sum, the stationary branch and the inputs used here; this text cites its version 1.2): https://github.com/tatashbar/payoff-correlation-typical-number-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25363143 (all versions).
- **Concentration of the Number of Nash Equilibria in Gaussian Bimatrix Games Across the Full Correlation Range** (concentration of the log count uniformly over the closed correlation interval): https://github.com/tatashbar/concentration-number-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25365353 (all versions).
- **The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games** (Gaussian payoffs correlated within each cell: conditions that any failure of convergence of the means a_n(r) must satisfy; it does not prove convergence, and whether the limit exists at every correlation remains open): https://github.com/tatashbar/dimension-limit-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25400153 (all versions).

## How to cite

Atashbar, T. (2026). *The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20.* Version 1.1, 18 December 2026. https://doi.org/10.5281/zenodo.25370097 (all versions); https://github.com/tatashbar/typical-number-nash-equilibria-correlation-minus-9-20. See `CITATION.cff`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line; see the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved records, data files and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
