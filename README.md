# Secants of Chow varieties of split forms and the quadratic exception

Qian Peng and Peiwei Wu · December 30, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification code](verify.py) · [All published versions on Zenodo](https://doi.org/10.5281/zenodo.25801263)

## Result

Let $X_{n,d,r}$ be the affine cone over the $r$th secant of the Chow variety of products of $d$ linear forms in $n$ variables over $\mathbb C$. For all positive integers $n,d,r$, put $h=\min(n,2r)$. Theorem 1.1 gives

$$
\dim X_{n,d,r}=
\begin{cases}
\min\left\{\binom{n+d-1}{d},r(1+d(n-1))\right\} & d\ne 2,\\
h(2n-h+1)/2 & d=2.
\end{cases}
$$

Projective dimension is one less. The defective cases are exactly $d=2$ with $2\le r<n/2$. This resolves the conjecture of Arrondo and Bernardi in the formulation of Torrance.

Lemma 2.1 allows prescribed multiplicities and one cofactor per chosen direction. Lemma 2.3 bounds codimension in terms of the intersection dimension, with equality in the single-family bound for quadrics. The proof treats ternary quartics and quintics by binary interpolation and uses ten restrictions at the ternary endpoint.

## Reproducing the calculation

The reference run used CPython 3.8.10 with the standard library and assertions enabled. From the directory containing `verify.py`, run

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The program constructs its own lists of formats, induction steps and matrices. It needs no external data or network access. A successful run exits with status zero and ends with `Finite domain exhausted. Sampled analytic chains verified.`

| Calculation | Formats | Scope |
| --- | ---: | --- |
| Finite domain in Section 8 | 193,668 | Both critical ranks, counting an integral quotient once |
| First calculation | 192,836 | Exact trace counts and insertion inequalities |
| Second calculation | 835 | The remaining 832 formats and three overlaps, with 1,628 distinct critical-rank tests |

The second calculation checks 73,216 distinct auxiliary states. Its 148 auxiliary matrices and two full differentials all attain their target ranks. Of the 150 matrices, 47 use the prime 8191, 102 use binary reduction and one uses the eight-element field. Section 10.2 gives the integer lift for the last case.

Sections 1–7 prove the geometric lemmas, the ternary endpoint and the uniform estimates for unbounded parameters. The script checks sample chains of those estimates and exhausts the finite domain. Sections 8–10 explain the mathematical meaning of each numerical test. The script does not formalize the geometric arguments or the uniform estimates.

The return value of `main()` is a dictionary indexed by the 1,628 recursive triples $(n,d,r)$. To collect the 150 successful matrix evaluations in memory, pass an empty list as `main(witnesses=records)`. Each entry records the state, field, seed and verified rank. The rank test uses the actual generated columns on each run.

### Regression cases

The fixed list in `staged()` contains 481 formats. Of these, 478 occur among the 832 deferred formats. The other three, $(6,53)$, $(6,55)$ and $(6,59)$, also pass the first calculation. The union has 835 formats. The proof of coverage starts from the full domain in Section 8.

All 934 critical ranks in the regression set pass. A lowercase symbol marks a calculation with a matrix among the descendants of its first cut. The direct differential has no descendants.

| First cut | No matrix below | Matrix below | Total |
| --- | ---: | ---: | ---: |
| Ordinary products (`O`, `o`) | 445 | 84 | 529 |
| Multiple projection (`E`, `e`) | 210 | 127 | 337 |
| Quadratic groups (`G`, `g`) | 10 | 8 | 18 |
| Both constructions (`J`, `j`) | 35 | 14 | 49 |
| Direct differential (`D`) | — | — | 1 |

## Formalization

A companion Lean 4 archive (`chow-variety-secant-dimension-arrondo-bernardi-lean4-v103.tar.gz`, namespace `Chow`) is distributed with release `v1.0.3` under Lean `4.35.0` and Mathlib revision `56a00585`. It comprises 308 modules and 1,701 named declarations (1,056 theorems, 23 instances, and 622 definitions), with 35,582 declarations checked via `lean4export 3.1.0`, `nanoda`, and Lean kernel replay.

The archive proves Lemmas 2.1, 2.3, 4.1, and 5.1, Corollary 2.2, and Propositions 6.1 and 7.1, together with Theorem 1.1 for $n=1,2$, $d=1,2$, both uniform ranges, and eleven kernel-checked differential-rank evaluation witnesses across six formats (`(3,3)`, `(3,4)`, `(3,5)`, `(4,3)`, `(4,4)`, `(5,3)`), as well as characteristic-zero full rank for the 150 representative `CaseNNN` matrices and numerical derivations for 835 formats (1,628 critical tests). The remaining domain `remainingFormat` ($n=3, d\ge 6$; $n=4, d\ge 5$; $n\ge 6, d=3$; and the remaining low-degree ranges) and the geometric instantiation of `bounded_second_stage` across the 835 formats remain open in Lean; see `SCOPE.md` inside the archive for the full inventory.

Because the Lean archive unpacks directly into its target directory, extract it into a dedicated subdirectory before checking `SHA256SUMS` and running the offline verification scripts (`check_*.py`, `certificates.py`, and `check_scope.py ../main.tex`; note that `check_geometry.py` requires `python-flint` and `audit.py check LOGDIR RAW` operates on the uncompressed `.ndjson` export):

```sh
mkdir -p lean4 && tar -xzf chow-variety-secant-dimension-arrondo-bernardi-lean4-v103.tar.gz -C lean4 && (cd lean4 && shasum -a 256 -c SHA256SUMS)
```

Note that `verify.py` in this repository checks assertions and must be run with `OMP_NUM_THREADS=1 python3 -I -B -W error verify.py` (without `-O`).

## Building and checking the archive

Compile the self-contained LaTeX source with Tectonic.

```sh
tectonic -X compile main.tex
```

The [SHA-256 manifest](SHA256SUMS.txt) covers the distributed PDF, LaTeX source, verifier, both metadata files and this README. To check the original files before rebuilding, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The PDF creation timestamp may change on recompilation. The [citation metadata](CITATION.cff) records the release and repository.

## Version note

Version `1.0.2` (preserving the original first-release date December 30, 2026) streamlines the specialization and tangent-column separation proofs and polishes the exposition while leaving every formal theorem statement and `verify.py` unchanged.

Version `1.0.3` (preserving the original first-release date December 30, 2026) adds the companion Lean 4 archive (`chow-variety-secant-dimension-arrondo-bernardi-lean4-v103.tar.gz`) and documents its verified scope and verification commands while leaving all formal theorem statements and `verify.py` unchanged.
