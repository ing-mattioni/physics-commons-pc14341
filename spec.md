# Verification specification — PC-14341

Everything a checker needs to re-implement the tests without reading `verify.py`. The theorem and the reason why check N implies it (for every level $w$) are in `proof.md`, Lemma 1: a sorted spectrum is a mixture of the vertices $(\frac1n,\dots,\frac1n,0,\dots,0)$, and by the triangle inequality the largest distance is reached on the first vertex exactly when N holds.

## Objects

For an integer $d\ge2$ (spin $j=(d-1)/2$), $N=d-1$, $x=0,\dots,N$ (with $m=j-x$), $L=0,\dots,N$:

- $\lambda_L=L(L+1)$; $b_L=\prod_{i=1}^{L}\frac{d-i}{d+i}$ (so $b_{N+1}=0$), $\beta_L=\sqrt{b_L}$; $B_L=\prod_{i=1}^{L}\frac{2d-i}{2d+i}$.
- $\Delta(x)=\Delta_{j,j-x}=\sum_{L}\frac{2L+1}{d}\langle j,j-x;L,0|j,j-x\rangle$ (Condon–Shortley). Equivalently $\Delta(x)=\sum_Lw_LQ_L(x)$, $w_L=(2L+1)\beta_L/d$, where $Q_L(0)=1$ and $u_x(Q_L(x)-Q_L(x+1))+u_{x-1}(Q_L(x)-Q_L(x-1))=\lambda_LQ_L(x)$, $u_x=(x+1)(N-x)$, $u_{-1}=0$.
- $g(x)=(-1)^x\Delta(x)$.
- Sorted eigenvalues $D_0\le\dots\le D_{d-1}$: $-g(1),-g(3),\dots$ (odd $x$ increasing), then $\dots,g(2),g(0)$ (even $x$ decreasing to 0).
- $y_i=\frac1d-D_i$, $Y_n=\sum_{i<n}y_i$, $c_n=\sqrt{n(d-n)/(d-1)}$.
- $\kappa(\lambda)=r/\sqrt{4d^2-r^2}$, $r=\sqrt{d(d+1)-\lambda}-\sqrt{d(d-1)-\lambda}$; $\kappa_L=\kappa(\lambda_L)=1/\bigl(\sqrt{d^2-L^2}+\sqrt{d^2-(L+1)^2}\bigr)$.
- $P=g(0)+g(1)$, $\Lambda=\sum_Lw_L\lambda_L^2\big/\sum_Lw_L\lambda_L$.

Small case, $d=2$: $\Delta=\bigl(\tfrac{1+\sqrt3}{2},\tfrac{1-\sqrt3}{2}\bigr)$, $Y_1=\tfrac{\sqrt3}{2}$; there is no $n\ge2$.
$d=3$: $\Delta=\bigl(\tfrac13+\tfrac1{\sqrt2}+\tfrac{5}{3\sqrt{10}},\ \tfrac13-\tfrac{10}{3\sqrt{10}},\ \tfrac13-\tfrac1{\sqrt2}+\tfrac{5}{3\sqrt{10}}\bigr)\approx(1.5675,-0.7208,0.1533)$.

## Part 1 — every $d$ in the range ($2\le d\le299$ in the certificate)

Interval or ball arithmetic; a strict inequality passes only if its sign is decided.

| Id | Statement |
|---|---|
| O | $g(0)>g(1)>\dots>g(N)>0$ |
| N | $Y_n>Y_1c_n$ for $n=2,\dots,d-1$ (for $n=d-1$ this is $g(0)-g(1)>\frac2d$) |
| S | $\sum_x\Delta(x)-1$ and $\sum_x\Delta(x)^2-d$ are intervals containing 0 of radius below $2^{-64}$ (a numerical confirmation, not an exact identity) |
| P3 | $\frac{2d}{d+1}\le g(0)\le2\sqrt{\frac{d}{d+1}}$ |
| T | exact rational arithmetic: $\sum_{L=0}^{N}(2L+1)\frac{b_L}{B_L}=\frac{2d^2}{d+1}$; $\sum_{L=0}^{N}(2L+1)B_L=2d-3d\,B_{N+1}$; $B_L^2\ge b_L$ for $L\le N$ |
| A | intervals containing 0, radius below $2^{-64}$ (same remark): $P-\frac1N\sum_Lw_L\lambda_L$; $\ g(0)-g(1)-\frac1N\sum_Lw_L\kappa_L\lambda_L$; for $d\ge3$, $\ \sum_Lw_L\lambda_L^2-N\bigl[2NP+2(N-1)(g(1)+g(2))\bigr]$ |
| J | for $d\ge3$: $P\,\kappa(\Lambda)\le g(0)-g(1)\le P\bigl[\kappa(0)+(\kappa(\lambda_N)-\kappa(0))\frac{\Lambda}{\lambda_N}\bigr]$ and $\kappa(\Lambda)\ge(4d^2-4\Lambda-2)^{-1/2}$ |

## Part 2 — constants of the analytic part, $D_0=300$

Exact or decided comparisons:

- $\frac{4d}{2d^2-1}\le\frac{2.00002}{d}$ at $d=300$; $\frac{16}{\sqrt{599}}\le0.6538$; $2.00002+0.6538\le2.654$;
- $2-\frac{4.654}{300}\ge1.9844$; $\frac{1.9844+0.85}{2}\ge1.4172$; $16\cdot3.4172=54.6752$; $16\cdot4.8344-8=69.3504$; $8\cdot6.654=53.232$; $54.6752-53.232=1.4432$; $\frac{69.3504}{1.4432}\le300$;
- $q(\theta)=300\frac{1-\theta^2}{4-\theta^2}$: $q(0.85)\ge7$, $q(0.63)\ge31$;
- $\frac{2(2d+1)(d+1)}{d(d-4)}<\sqrt{17}$ at $d=300$;
- for $m=2,\dots,16$, with $\theta=0.85$ if $m\le4$ and $\theta=0.63$ otherwise: $\theta\ge\frac{2}{\sqrt m+1}$ and $(\sqrt m+1)\theta-\frac{\sqrt m+2}{300}\ge2$.

## Part 3 — sanity beyond the range (not needed by the proof)

For $d=300$ and $d=340$: all of Part 1, and $P\ge4-\frac{6.654}{d}$, $g(1)\ge2-\frac{4.654}{d}$, $g(2)\ge0.85$, $\Lambda\ge3.4172d-4.8344$, $Y_n\ge\min(n,d-n)\frac{d-4}{2(d+1)}$ for $1\le n\le d-1$, $g(x)\ge0.85$ for $x\le7$, $g(x)\ge0.63$ for $x\le31$.

## Certificate

`certificate.json`: range, the outcome of every constant check, one row per $d$ with the outcome of each check, the working precision, the smallest ratio $Y_n/(Y_1c_n)$ over $n\ge2$ (lower endpoint of its enclosure, stored as the nearest double) and its $n$, the value $(d-1)\bigl(d(g(0)-g(1))-2\bigr)$, and floating-point $g(0)$, $g(1)$, $Y_1$ for comparison.

## What the computation does not prove

The Theorem for $d\ge300$ rests on the written proof; Part 2 checks its constants at $d=300$ only (the proof says why each bound persists for larger $d$) and Part 3 checks, at two values of $d$, its intermediate bounds. The link between $\Delta(x)$ and the Clebsch–Gordan sum is the object of PC-14342 (checked there for $d\le200$ by an independent program).
