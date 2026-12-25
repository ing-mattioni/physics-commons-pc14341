# PC-14341 — the smallest ball containing the absolutely Wigner bounded spin states

Physics Commons problem [PC-14341](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14341): Conjecture 1 (eq. (36)) of Denis, Davis, Mann, Martin, *Polytopes of Absolutely Wigner Bounded Spin States*, Quantum 8, 1550 (2024), [arXiv:2304.09006](https://arxiv.org/abs/2304.09006).

## Result

The conjecture is true for every spin $j\ge\tfrac12$. With $d=2j+1$: for $\Delta_{j,j-1}\le w\le\frac1d$, the largest Hilbert–Schmidt distance from the maximally mixed state among the states whose whole unitary orbit has Wigner function $\ge w$ is
$$r_{\mathrm{out}}=\sqrt{1-\tfrac1d}\;\frac{\frac1d-w}{\frac1d-\Delta_{j,j-1}},$$
attained by the spectrum $\bigl(\omega,\tfrac{1-\omega}{d-1},\dots,\tfrac{1-\omega}{d-1}\bigr)$.

The proof ([`proof.md`](proof.md)) is analytic for $d\ge300$ and computer-assisted for $2\le d\le299$.

## Earlier work

X. Wang and X. Hou, *Exact Outradii of Absolutely Wigner-Bounded Polytopes and Sharp Purity Thresholds for Spin Wigner Positivity* (Zenodo, [doi:10.5281/zenodo.24581225](https://doi.org/10.5281/zenodo.24581225), public since 27 November 2026) already has: the equivalence of step 1 below (their Theorem 2), the tight inequality of step 2 for every $d\ge3$ (Theorem 3(c)), the conjecture for $j\le9$ (Theorem 3(d)), and the conjecture for every spin under the assumption $\Delta_{j,j-1}\le\Delta_{j,m}\le\Delta_{j,j}$ (Theorem 3(e)).

That assumption follows from the ordering proved in PC-14342, so their Theorem 3(e) with that ordering already gives the conjecture. This repository, written without knowledge of that preprint, completes the conjecture for all spins with a separate proof of steps 2 and 3.

## How

Let $D_0\le\dots\le D_{d-1}$ be the eigenvalues of the kernel, $y_i=\frac1d-D_i$, $Y_n=y_0+\dots+y_{n-1}$.

1. By the triangle inequality in the ordered simplex, the conjecture is equivalent to $Y_n\ge Y_1\sqrt{n(d-n)/(d-1)}$ for $1\le n\le d-1$.
2. The tight case is $n=d-1$: $\Delta_{j,j}+\Delta_{j,j-1}\ge\frac2d$, which holds with a relative margin of about $1/d$. It follows from the identity $|\Delta_{j,j}|-|\Delta_{j,j-1}|=\frac1N\sum_Lw_L\kappa(\lambda_L)\lambda_L$ of the companion problem PC-14342, the convexity of $\kappa$ (Jensen and chord bounds), and $\frac{2d}{d+1}\le\Delta_{j,j}\le2\sqrt{\frac{d}{d+1}}$.
3. The other $n$ follow from $\sum_m\Delta_{j,m}^2=d$, the ordering of the moduli and the concavity of $Y_n$.

## Depends on

The sign and ordering of the kernel eigenvalues (PC-14342): proof in [physics-commons-pc14342](https://github.com/ing-mattioni/physics-commons-pc14342) (Physics Commons issue 6934); an independent proof is in issue 6920.

## Checking

```
pip install -r code/requirements.txt
python code/verify.py --out certificate.json          # about one minute
python code/indep/check_independent.py                # independent program
```

Expected last line of `verify.py`: `RESULT: ALL PASS`. [`spec.md`](spec.md) lists the checks: the inequalities for every $2\le d\le299$ in ball arithmetic, and the constants of the analytic part.

## Files

| File | Content |
|---|---|
| `proof.md` | statement and proof |
| `spec.md` | definition of every check |
| `certificate/certificate.json`, `check_output.txt` | results of `verify.py` |
| `code/verify.py` | verifier |
| `code/indep/` | independent verifier, its output and negative controls |
| `log.md` | how the work went |
| `trace/` | redacted AI session transcript |

## Scope and credits

The theorem holds for all spins only together with the computation for $d\le299$ and with the result of PC-14342. Nothing is claimed about the other conjectures of the source paper.

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 24 December 2026; *Earlier work* added on 25 December. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
