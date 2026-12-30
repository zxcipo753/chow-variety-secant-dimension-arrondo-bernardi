# Secants of Chow varieties of split forms and the quadratic exception

Qian Peng and Peiwei Wu · December 30, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification code](verify.py)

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

## Reproducing the calculation

Use Python 3.8 or later with the standard library and assertions enabled. From the directory containing `verify.py`, run

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The program constructs its own lists of formats, induction steps and matrices. It needs no external data or network access. A successful run exits with status zero and ends with `All finite cases and boundary checks passed.`

| Calculation | Formats | Scope |
| --- | ---: | --- |
| Finite domain in Section 8 | 193,668 | Both critical ranks, counting an integral quotient once |
| First calculation | 192,836 | Exact trace counts and insertion inequalities |
| Second calculation | 835 | The remaining 832 formats and three overlaps, with 1,628 distinct critical-rank tests |
| Separately enumerated subset | 481 | All 934 critical-rank tests pass, leaving 0 of 481 unresolved |

The second calculation checks 73,216 distinct auxiliary states. Its 148 auxiliary matrices and two full differentials all attain their target ranks. Of the 150 matrices, 47 use the prime 8191, 102 use binary reduction and one uses the eight-element field. Section 10.2 gives the integer lift for the last case.

Sections 1–7 prove the geometric lemmas, the ternary endpoint and the uniform estimates for unbounded parameters. The script checks sample chains of those estimates and exhausts the finite domain. Sections 8–10 explain the mathematical meaning of each numerical test. The script does not formalize the geometric arguments or the uniform estimates.

For the per-rank derivations, `main()` returns a dictionary indexed by $(n,d,r)$. In the 481-format summary, `O` denotes ordinary products, `E` a multiple projection, `G` quadratic groups, `J` both constructions and `D` a direct differential. Lowercase symbols indicate a matrix in a descendant state. The dictionary and the printed counts are generated in memory.

## Building and checking the archive

Compile the self-contained LaTeX source with Tectonic.

```sh
tectonic -X compile main.tex
```

The [SHA-256 manifest](SHA256SUMS.txt) covers the distributed PDF, LaTeX source, verifier, citation file and this README. To check the original files before rebuilding, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The PDF creation timestamp may change on recompilation. The [citation metadata](CITATION.cff) records the release and repository.
