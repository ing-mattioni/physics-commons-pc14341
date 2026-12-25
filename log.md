# Work log — PC-14341

Times are local (UTC+1), 24 December 2026. Work by Claude (AI agent) in one session, right after PC-14342 (same kernel); the contributor chose this problem when asked how to go on.

## Reduction (21:39–21:42)

- The set of AWB($w$) spectra is the ordered simplex cut by one half-space (Proposition 1 of the source paper). Writing a sorted spectrum as a mixture of the vertices $v_n=(\frac1n,\dots,\frac1n,0,\dots)$ and using the triangle inequality, the conjecture becomes the family (N): $Y_n\ge Y_1\sqrt{n(d-n)/(d-1)}$, $n=1,\dots,d-1$, on partial sums of the sorted kernel eigenvalues.
- First numerical look ($d\le200$, values from the PC-14342 verifier): (N) holds everywhere; for $d\ge6$ the tightest case is $n=d-1$, i.e. $\Delta_{j,j}+\Delta_{j,j-1}\ge2/d$, with ratio $1+O(d^{-2})$.

## The tight case: what did not work (21:42–21:55)

- Crude bounds fail: the contraction of issue 6920 gives $g(0)-g(1)\ge8d/(2d+1)^2$, just below $2/d$; the ratio bound of PC-14342 likewise.
- A direct estimate of the positive sum $\sum_k\lambda_k\beta_k\gamma_k\ge2N$ needs two corrections of size $\pm4$ against a margin of 2.
- Comparison of $\beta_L$ with one exactly summable weight ($b_L/B_L$) loses too much for $g(0)+g(1)$ ($4-10/d$ instead of $4-4/d$); a two-weight mixture would be sharp but long.
- Expansions in the binomial basis of issue 6920 would work but need second-order upper bounds.

## The tight case: what worked (21:55–21:58)

- Jensen's inequality for the convex function $\kappa$ of PC-14342 gives $g(0)-g(1)\ge P\,\kappa(\Lambda)$ with $P=g(0)+g(1)$ and $\Lambda$ a ratio of moments; the chord bound gives the reverse estimate and hence $P\ge4-6.654/d$.
- $2d/(d+1)\le g(0)\le2\sqrt{d/(d+1)}$ from one telescoping sum and Cauchy–Schwarz.
- $\sum_xg(x)^2=d$ with the ordering gives $g(x)\ge\theta$ on an explicit initial range; this also settles all the other $n$ together with the concavity of $Y_n$.
- Constants close for $d\ge300$; smaller $d$ by computation.

## Verification (21:58–22:15)

- `verify.py`: (N) and all auxiliary statements for $2\le d\le299$ in ball arithmetic, the 42 constants of the analytic part, and the intermediate bounds at $d=300$, $340$: all pass, 30 s.
- Adversarial reading of the proof (sub-agent, Claude Opus 5.6, given the note and the note of PC-14342 only): every step re-derived, no error or gap; (N) confirmed with its own program for all $d\le310$ and for $d=340,400,500,700,1000$; the formula reproduced by direct maximisation over the vertices for $d\le40$. Incorporated: a false side remark on monotonicity in section 3 corrected, monotonicity in $d$ stated where a bound proved at $d=300$ is reused, notation clashes removed, the exact role of the computation stated.
- Independent verifier (second sub-agent, from `spec.md` only): eigenvalues from Racah's formula, all checks pass for $2\le d\le299$ and $d=300,340$, values identical to the certificate; 47 negative controls, of which 3 are not rejected by check N alone but by other checks (see `code/indep/REPORT.md`). It found one wrong remark in the specification (P3 at $d=2$ is not an equality), now removed.
- A web search for an existing proof of the conjecture found none. One hit, arXiv:2602.22336, concerns discrete Wigner functions of qudits and a different conjecture. (This search missed the preprint of Wang and Hou: see the next section.)

## After the review of issue 7058 (25 December)

- The reviewers pointed to the preprint of X. Wang and X. Hou (Zenodo, doi:10.5281/zenodo.24581225, public since 27 November 2026). Read on 25 December: the manuscript source at tag `v2.0.0` of the repository the Zenodo record points to (introduction, the sections on the spectral criterion and on the SU(2) kernel, discussion). Its Lean files and scripts were not opened or run.
- It contains the reduction to (N), the tight inequality for every $d\ge3$, the conjecture for $j\le9$, and a proof for all spins under an assumption that follows from the ordering of PC-14342.
- `proof.md` and `README.md` now credit it and restate what is new: the completion of the conjecture for all spins, with a separate proof. No mathematics, code or certificate was changed.
