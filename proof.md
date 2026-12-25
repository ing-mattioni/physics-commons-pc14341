# The smallest ball containing the absolutely Wigner bounded spin states

Physics Commons PC-14341. Source: Denis, Davis, Mann, Martin, *Polytopes of Absolutely Wigner Bounded Spin States*, Quantum 8, 1550 (2024), arXiv:2304.09006, Conjecture 1 (eq. (36)).

## Statement

For a spin $j\ge\tfrac12$ put $d=2j+1$. $W_\rho(\mathbf n)=\mathrm{Tr}[\rho\,\Delta(\mathbf n)]$ is the spherical Wigner function; the kernels $\Delta(\mathbf n)$ are the rotations of the north-pole kernel, which is diagonal in the spin-projection basis with eigenvalues $\Delta_{j,\mu}=\sum_{L=0}^{2j}\frac{2L+1}{d}\langle j,\mu;L,0|j,\mu\rangle$, $\mu=-j,\dots,j$. A spectrum is *absolutely Wigner bounded at $w$* (AWB($w$)) if $W_\rho(\mathbf n)\ge w$ for all $\mathbf n$ and all density operators $\rho$ with that spectrum.

**Theorem.** For every $j\ge\tfrac12$ and every $w$ with $\Delta_{j,j-1}\le w\le\frac1d$,
$$\max\bigl\{\lVert\rho-\tfrac1d I\rVert_2:\ \rho\text{ with an AWB}(w)\text{ spectrum}\bigr\}=\sqrt{1-\tfrac1d}\;\frac{\frac1d-w}{\frac1d-\Delta_{j,j-1}} .$$
The maximum is attained by the spectrum $\bigl(p,\tfrac{1-p}{d-1},\dots,\tfrac{1-p}{d-1}\bigr)$ with $p-\frac1d=\bigl(1-\frac1d\bigr)\frac{1/d-w}{1/d-\Delta_{j,j-1}}$.

The set of these states is invariant under unitary conjugation and the smallest ball containing a bounded set is unique, so that ball is centred at $\frac1dI$ and the Theorem gives its radius.

The proof is analytic for $d\ge300$ and uses a certified computation for $3\le d\le299$ (section 3).

## Earlier work

The preprint [WH] of X. Wang and X. Hou (public since 27 November 2026), which we did not know when this note was written, already contains:

- the equivalence of the Theorem with the inequalities (N) of section 1 ([WH], Theorem 2; Lemma 1 below);
- the tight inequality $\Delta_{j,j}+\Delta_{j,j-1}>\frac2d$ for every $d\ge3$ ([WH], Theorem 3(c); section 2.2 below proves it for $d\ge300$);
- the Theorem for $j\le9$ ([WH], Theorem 3(d));
- the Theorem for every spin under the assumption $\Delta_{j,j-1}\le\Delta_{j,m}\le\Delta_{j,j}$ for all $m$ ([WH], Theorem 3(e)); [WH] leaves this assumption open for $j\ge\frac{19}{2}$.

That assumption is part of the ordering (W1) of section 0, proved later in PC-14342 (the sign part of (W1) is also [WH], Theorem 3(a)). So [WH], Theorem 3(e), together with (W1), already gives the Theorem for every spin.

What this note adds is the completion of the conjecture for all spins, with a separate proof of (N) from (W1): sections 2.1–2.3 for $d\ge300$ (Jensen and chord bounds for the function $\kappa$ of PC-14342, and $\sum_m\Delta_{j,m}^2=d$) and a certified computation for $d\le299$. Of [WH] we read the manuscript, where the proofs are sketches backed by a Lean formalisation; we did not check that formalisation.

## 0. Inputs

**[W]** is the proof note of PC-14342 (`proof.md` of github.com/ing-mattioni/physics-commons-pc14342, commit `9bd3cfe`). We keep its notation: $N=2j$, $x=j-\mu\in\{0,\dots,N\}$, $\lambda_L=L(L+1)$, $b_L=\prod_{i\le L}\frac{d-i}{d+i}$, $\beta_L=\sqrt{b_L}$, $\Delta(x)=\Delta_{j,j-x}$, $g(x)=(-1)^x\Delta(x)$. From [W] we use:

- (W1) $g(0)>g(1)>\dots>g(N)>0$ ([W], Theorems 1 and 2; an independent proof is in Physics Commons issue 6920).
- (W2) $\Delta(x)=\sum_{L=0}^{N}w_LQ_L(x)$ with $w_L=(2L+1)\beta_L/d>0$, $Q_L(0)=1$, $Q_L(1)=1-\lambda_L/N$; the vectors $(-1)^xQ_L(x)$ are eigenvectors, with eigenvalues $\lambda_L$, of the matrix $M$ with $M_{x,x}=u_x+u_{x-1}$, $M_{x,x+1}=M_{x+1,x}=u_x$, $u_x=(x+1)(N-x)$. Hence $(M^ng)(0)=\sum_Lw_L\lambda_L^n$. The vectors $t_L=\sqrt{(2L+1)b_L/d}\,Q_L$ are orthonormal, $t_0$ is constant, and $\Delta=\sum_L\sqrt{(2L+1)/d}\,t_L$.
- (W3) $g(0)-g(1)=\frac1N\sum_Lw_L\,\kappa(\lambda_L)\,\lambda_L$ ([W], identity (2) at $x=0$), where $\kappa(\lambda)=r/\sqrt{4d^2-r^2}$, $r=\sqrt{d(d+1)-\lambda}-\sqrt{d(d-1)-\lambda}$. On the closed interval $[0,\lambda_N]$ the function $\kappa$ is a convergent power series with non-negative coefficients ([W], Lemma 4), hence convex; $\kappa(\lambda)^{-2}=2v-1+2\sqrt{v^2-d^2}$ with $v=d^2-\lambda$; $\kappa(0)=1/(d+\sqrt{d^2-1})$, $\kappa(\lambda_N)=1/\sqrt{2d-1}$.

From (W2): $\sum_x\Delta(x)=1$ and $\sum_x\Delta(x)^2=\sum_L\frac{2L+1}{d}=d$, i.e.
$$\sum_x(-1)^xg(x)=1,\qquad\sum_xg(x)^2=d. \tag{0}$$

By (W1) the eigenvalues in increasing order are $D_0\le\dots\le D_{d-1}$:
$$-g(1)<-g(3)<\dots<0<\dots<g(2)<g(0),$$
so $D_0=\Delta_{j,j-1}$ and $D_{d-1}=\Delta_{j,j}$. Put
$$y_i=\tfrac1d-D_i,\qquad Y_n=\sum_{i<n}y_i\quad(0\le n\le d),\qquad c_n=\sqrt{\frac{n(d-n)}{d-1}} .$$
$y_i$ is strictly decreasing and $Y_d=0$, so $n\mapsto Y_n$ is concave with $Y_0=Y_d=0$, and $Y_n>0$ for $0<n<d$. There are $n_-=\lfloor d/2\rfloor$ negative eigenvalues and $n_+=\lceil d/2\rceil$ positive ones;
$$Y_n=\frac nd+\sum_{k=0}^{n-1}g(2k+1)\ \ (n\le n_-),\qquad Y_{d-s}=\sum_{k=0}^{s-1}g(2k)-\frac sd\ \ (s\le n_+). \tag{1}$$

**Rearrangement.** For a spectrum $p_1\ge\dots\ge p_d$, the minimum of $\mathrm{Tr}[\rho\,\Delta(\mathbf n)]$ over all $\rho$ with that spectrum and all $\mathbf n$ is $\sum_ip_iD_{i-1}$ (the diagonal of $\rho$ in an eigenbasis of $\Delta(\mathbf n)$ is majorized by its spectrum; this is Proposition 1 of the source paper). So the spectrum is AWB($w$) iff $\sum_ip_iD_{i-1}\ge w$.

## 1. Reduction to inequalities on the kernel eigenvalues

**Lemma 1.** Suppose that
$$Y_n\ \ge\ Y_1\,c_n\qquad(1\le n\le d-1). \tag{N}$$
Then the Theorem holds. (Conversely, if (N) fails for some $n$, the spectrum $(\frac1n,\dots,\frac1n,0,\dots,0)$ violates the formula at $w=\frac1d-\frac{Y_n}{n}$.) This equivalence is [WH], Theorem 2, where (N) is the criterion $(\star)$.

*Proof.* Let $v_n=(\frac1n,\dots,\frac1n,0,\dots,0)$ ($n$ non-zero entries) and write $p=\sum_{n=1}^da_nv_n$ with $a_n=n(p_n-p_{n+1})\ge0$ ($p_{d+1}=0$), $\sum_na_n=1$. Then $\sum_ip_iD_{i-1}=\sum_na_n\bigl(\frac1d-\frac{Y_n}{n}\bigr)$, so $p$ is AWB($w$) iff
$$\sum_{n<d}a_n\,\frac{Y_n}{n}\le H:=\tfrac1d-w .$$
Since $v_d=\frac1d(1,\dots,1)$ and $\lVert v_n-v_d\rVert^2=\frac{d-n}{nd}$, the triangle inequality gives
$$\lVert\rho-\tfrac1dI\rVert_2=\Bigl\lVert\sum_{n<d}a_n(v_n-v_d)\Bigr\rVert\le\sum_{n<d}a_n\frac{Y_n}{n}\cdot\frac{\sqrt{n(d-n)/d}}{Y_n}\le H\,\max_{n<d}\frac{\sqrt{n(d-n)/d}}{Y_n}=H\,\frac{\sqrt{(d-1)/d}}{Y_1},$$
the last step by (N). This is the claimed value because $Y_1=\frac1d-\Delta_{j,j-1}$. For $0\le H\le Y_1$, i.e. $\Delta_{j,j-1}\le w\le\frac1d$, the choice $a_1=H/Y_1$, $a_d=1-a_1$ is AWB($w$) and gives equality. $\square$

## 2. Proof of (N)

(N) is an equality for $n=1$; this settles $d=2$. For $3\le d\le299$, (N) is checked by a certified computation (section 3). **From now on $d\ge300$.**

### 2.1 Elementary bounds

**Lemma 2.** $\dfrac{2d}{d+1}\le g(0)\le2\sqrt{\dfrac{d}{d+1}}<2$.

*Proof.* Let $B_L=\prod_{i\le L}\frac{2d-i}{2d+i}$. (i) $B_L\ge\beta_L$, because $\sqrt{\frac{d-L}{d+L}}\le\frac{2d-L}{2d+L}$: indeed $(d+L)(2d-L)^2-(d-L)(2d+L)^2=2L^3$. (ii) $\sum_{L=0}^{N}(2L+1)\frac{b_L}{B_L}=\frac{2d^2}{d+1}$: with $C_L=\frac{(d+L)(2d-L)}{d+1}\frac{b_L}{B_L}$ one checks $C_L-C_{L+1}=(2L+1)\frac{b_L}{B_L}$, and $C_{N+1}=0$ since $b_{N+1}=0$. (iii) $\sum_{L=0}^{N}(2L+1)B_L=2d-3d\,B_{N+1}\le2d$, by $(2d+L)B_L-(2d+L+1)B_{L+1}=(2L+1)B_L$.
Now $d\,g(0)=\sum_L(2L+1)\beta_L\ge\sum_L(2L+1)\beta_L\frac{\beta_L}{B_L}=\frac{2d^2}{d+1}$ by (i), (ii); and by Cauchy–Schwarz with (ii), (iii), $(d\,g(0))^2\le\frac{2d^2}{d+1}\cdot2d$. $\square$

**Lemma 3.** Let $0<\theta<1$. Then $g(x)\ge\theta$ for every integer $0\le x\le q(\theta):=d\,\dfrac{1-\theta^2}{4-\theta^2}$.

*Proof.* Let $K$ be the number of $x$ with $g(x)\ge\theta$. By (0) and Lemma 2, $d=\sum_xg(x)^2<4K+(d-K)\theta^2$, so $K>q(\theta)$; by (W1) these are $x=0,\dots,K-1$. $\square$

For $d\ge300$: $q(0.85)\ge25$ and $q(0.63)\ge50$ ($q$ is proportional to $d$).

### 2.2 The case $n=d-1$: $g(0)-g(1)\ge\frac2d$

By (1), (N) for $n=d-1$ reads $g(0)-\frac1d\ge g(1)+\frac1d$. [WH], Theorem 3(c), proves this inequality for every $d\ge3$ by other means; the proof below is independent of it.

Put $P=g(0)+g(1)$. By (W2), $\sum_Lw_L\lambda_L=(Mg)(0)=NP$ and
$$\sum_Lw_L\lambda_L^2=(M^2g)(0)=N\bigl[2N\,P+2(N-1)\,(g(1)+g(2))\bigr].$$
So $\pi_L=w_L\lambda_L/(NP)$ are probabilities with mean
$$\Lambda:=\sum_L\pi_L\lambda_L=2N+2(N-1)\,\frac{g(1)+g(2)}{P}\in[0,\lambda_N],$$
and by (W3) $g(0)-g(1)=P\sum_L\pi_L\kappa(\lambda_L)$. Since $\kappa$ is convex on $[0,\lambda_N]$, Jensen's inequality and the chord bound give
$$P\,\kappa(\Lambda)\ \le\ g(0)-g(1)\ \le\ P\Bigl[\kappa(0)+\bigl(\kappa(\lambda_N)-\kappa(0)\bigr)\frac{\Lambda}{\lambda_N}\Bigr]. \tag{2}$$

*Upper bound.* $P<2g(0)<4$; $\Lambda\le4N-2$ because $g(2)<g(0)$; $\lambda_N=Nd$; $\kappa(0)\le\frac{d}{2d^2-1}$ (as $\sqrt{d^2-1}\ge d-\frac1d$). Hence
$$g(0)-g(1)<\frac{4d}{2d^2-1}+\frac{16}{d\sqrt{2d-1}}\le\frac{2.00002}{d}+\frac{0.6538}{d}\le\frac{2.654}{d}\qquad(d\ge300),$$
because $d$ times each of the two terms decreases with $d$. With Lemma 2:
$$P=2g(0)-(g(0)-g(1))\ge4-\frac{6.654}{d},\qquad g(1)\ge2-\frac{4.654}{d}\ge1.9844 .$$

*Lower bound.* $g(2)\ge0.85$ (Lemma 3) and $2/P>\frac12$, so $\Lambda\ge2N+(N-1)\frac{1.9844+0.85}{2}\ge3.4172\,d-4.8344$. Since $\sqrt{v^2-d^2}\le v-\frac{d^2}{2v}$ and $v\le d^2$,
$$\kappa(\lambda)^{-2}\le4v-1-\frac{d^2}{v}\le4d^2-4\lambda-2 .$$
By (2), $g(0)-g(1)\ge\frac2d$ follows from $P^2\ge16-\dfrac{16\Lambda+8}{d^2}$. Now $P^2\ge16-\frac{53.232}{d}$ and $16\Lambda+8\ge54.6752\,d-69.3504$, so it suffices that $\frac{1.4432}{d}\ge\frac{69.3504}{d^2}$, true for $d\ge49$. $\square$

### 2.3 The cases $2\le n\le d-2$

Write $s=\min(n,d-n)$. By (W1) and Lemma 2, $Y_1=\frac1d+g(1)<2+\frac1d$, and $c_n\le\sqrt s$.

*(a) $s\ge17$.* By (0) and $g\le g(0)<2$: $\sum_xg(x)\ge\frac{1}{g(0)}\sum_xg(x)^2>\frac d2$. By (W1), $\sum_{x\ \mathrm{odd}}g(x)\ge\sum_{x\ge2\ \mathrm{even}}g(x)$, so $\sum_{x\ \mathrm{odd}}g(x)\ge\frac12\bigl(\sum_xg(x)-g(0)\bigr)>\frac d4-1$, and by (1) $Y_{n_-}>\frac d4-1$. By concavity, $Y_n\ge\frac{n}{n_-}Y_{n_-}$ for $n\le n_-$ and $Y_n\ge\frac{d-n}{n_+}Y_{n_-}$ for $n\ge n_-$; as $n_\pm\le\frac{d+1}{2}$,
$$Y_n\ \ge\ s\,\frac{d-4}{2(d+1)} .$$
This is $\ge(2+\frac1d)\sqrt s>Y_1c_n$ as soon as $\sqrt s\ge\frac{2(2d+1)(d+1)}{d(d-4)}$; the right side decreases in $d$ and is $4.075<\sqrt{17}$ at $d=300$.

*(b) $n=s$, $2\le s\le16$.* Let $\theta=0.85$ if $s\le4$ and $\theta=0.63$ otherwise; by Lemma 3, $g(x)\ge\theta$ for $x\le2s-1$. By (1), $Y_s\ge\frac sd+g(1)+(s-1)\theta$, and this is $\ge(\frac1d+g(1))\sqrt s$ because $\frac sd\ge\frac{\sqrt s}{d}$, $g(1)<2$ and $\theta\ge\frac{2}{\sqrt s+1}$ (largest values of the right side: $0.8285$ at $s=2$, $0.6181$ at $s=5$).

*(c) $n=d-s$, $2\le s\le16$.* With the same $\theta$, by (1) and section 2.2, $Y_{d-s}\ge g(0)+(s-1)\theta-\frac sd\ge g(1)+(s-1)\theta-\frac{s-2}{d}$. This is $\ge(\frac1d+g(1))\sqrt s$ if $(\sqrt s+1)\,\theta-\frac{\sqrt s+2}{d}\ge2$ (divide by $\sqrt s-1$, use $s-2+\sqrt s=(\sqrt s-1)(\sqrt s+2)$ and $g(1)<2$). The left side increases with $d$ and, in each of the two ranges, with $s$; at $d=300$ it equals $2.040$ for $s=2$ and $2.024$ for $s=5$.

The cases $n=1$, $n=d-1$, (a), (b), (c) cover all $n$. $\square$

## 3. Computer part

Given (W1), the only thing the proof takes from the computer is (N) for $3\le d\le299$ and $2\le n\le d-1$.

`verify.py` computes $\Delta(x)=\sum_Lw_LQ_L(x)$ from exact rational values of $Q_L(x)$ (three-term recurrence) and ball arithmetic for the square roots, and checks, with rigorous error bounds:

- for every $2\le d\le299$: the ordering (W1) and (N) for all $n\ge2$, strictly. The smallest ratio $Y_n/(Y_1c_n)$ is $1.0000113$, at $d=299$, $n=298$;
- for the same $d$, as cross-checks of the analytic part: (0), Lemma 2 and its three identities, the two moment formulas, (W3), inequality (2) and the bound on $\kappa$;
- every numerical constant of section 2 at $d=300$;
- for $d=300$ and $d=340$: (N) and the intermediate bounds of section 2 directly.

An independent program computes $\Delta(x)$ from the Clebsch–Gordan sum (Racah's formula) and repeats the checks (`code/indep/`).

Observation, not used: in the computed range the tightest case is $n=d-1$ for every $d\ge6$, and $(d-1)\bigl(d\,(g(0)-g(1))-2\bigr)$ decreases from $d=7$ on, to $2.010$ at $d=299$.

## References

- J. Denis, J. Davis, R. B. Mann, J. Martin, Quantum 8, 1550 (2024), arXiv:2304.09006: Proposition 1 (the criterion), Conjecture 1 (the statement proved here).
- [W] Proof note of PC-14342, github.com/ing-mattioni/physics-commons-pc14342 (Physics Commons issue 6934); the ordering is also proved in Physics Commons issue 6920.
- [WH] X. Wang and X. Hou, *Exact Outradii of Absolutely Wigner-Bounded Polytopes and Sharp Purity Thresholds for Spin Wigner Positivity*, Zenodo, https://doi.org/10.5281/zenodo.24581225 (version 2.0.0, 27 November 2026): Theorems 2 and 3. Read: the manuscript source at tag `v2.0.0` of github.com/vexpaer/spin-wigner-purity-bounds, the repository the Zenodo record points to.
