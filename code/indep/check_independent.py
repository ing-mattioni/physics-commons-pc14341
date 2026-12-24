"""Independent check of the claims on absolutely Wigner bounded states (PC-14341).

Written from the verification specification only.  The eigenvalues Delta(x) are
computed from the Clebsch-Gordan sum: every coefficient <j,j-x;L,0|j,j-x> comes
from Racah's closed formula as a sign and an exact rational square; square roots
and sums are then enclosed with python-flint balls (arb), at a precision raised
until every comparison is decided.  The recurrence for Q_L is used only to check
that the second definition of Delta in the specification is the same (exactly).

Usage:  python check_independent.py [--dmax 299] [--extra 300 340] [--jobs N]
                                    [--certificate FILE | --no-compare]
Exit code 0 only if every check passes.  Needs python-flint; sympy is used only
to test the Clebsch-Gordan routine (d <= 6), mpmath only to repeat the checks O,
N and S with a second interval library (d <= 40).
"""
import argparse
import json
import math
import multiprocessing as mp
import os
import sys
import time

from flint import arb, ctx, fmpq, fmpz_poly

HERE = os.path.dirname(os.path.abspath(__file__))
PREC_START, PREC_MAX, REPORT_PREC = 192, 6144, 512
D_SYMPY, D_GENERIC, D_IV = 6, 30, 40              # ranges of the cross-checks
D0 = 300                                          # first d of the analytic part
FACT = [1]


def fact(n):
    while len(FACT) <= n:
        FACT.append(FACT[-1] * len(FACT))
    return FACT[n]


# ---------------------------------------------------------------- outcomes
# A check returns None when it passes, otherwise a text with the first failure.
def first(gen):
    return next((r for r in gen if r), None)


def positive(ball, what):
    """None if ball > 0 is certified, else the reason."""
    if ball > 0:
        return None
    kind = "certified false" if ball <= 0 else "undecided"
    return f"{what}: {kind}, difference {ball.str(12)}"


def nonneg(ball, what):
    """None if ball >= 0 is certified, else the reason."""
    if ball >= 0:
        return None
    kind = "certified false" if ball < 0 else "undecided"
    return f"{what}: {kind}, difference {ball.str(12)}"


def zero(ball, what):
    """None if the ball contains 0 and its radius is below 2^-64."""
    if not ball.contains(0):
        return f"{what}: certified false, residual {ball.str(12)}"
    if not ball.rad() < arb(2) ** -64:
        return f"{what}: undecided, radius {ball.rad().str(5)}"
    return None


# ---------------------------------------------------------------- objects
def racah_cg(tj1, tm1, tj2, tm2, tJ, tM):
    """<j1 m1; j2 m2 | J M> from Racah's formula, all arguments doubled.
    Returns (sign, square) with square an exact rational."""
    if tm1 + tm2 != tM or tJ > tj1 + tj2 or tJ < abs(tj1 - tj2):
        return 0, fmpq(0)
    a, b, c = (tj1 + tj2 - tJ) // 2, (tj1 + tJ - tj2) // 2, (tj2 + tJ - tj1) // 2
    p, q = (tj1 - tm1) // 2, (tj2 + tm2) // 2
    s, comb = 0, math.comb
    for k in range(max(0, p - b, q - c), min(a, p, q) + 1):
        t = comb(a, k) * comb(b, p - k) * comb(c, q - k)
        s += -t if k & 1 else t
    num = (tJ + 1) * s * s
    for n in (tJ + tM, tJ - tM, tj1 + tm1, tj1 - tm1, tj2 + tm2, tj2 - tm2):
        num *= fact(n // 2)
    den = fact(a + b + c + 1) * fact(a) * fact(b) * fact(c)
    return (s > 0) - (s < 0), fmpq(num, den)


def cg_table(d):
    """C[L][x] = <j,j-x; L,0 | j,j-x> as (sign, square), all x at once.

    Here a = c = q = L, b = N-L, p = x in Racah's formula, so its alternating sum
    s(x) = sum_k (-1)^k C(L,k)^2 C(N-L,x-k) is the coefficient of z^x in
    [sum_k (-1)^k C(L,k)^2 z^k] (1+z)^(N-L); the factor in front becomes
    d (x!(N-x)!)^2 / ((d+L)! (N-L)!)."""
    N, C = d - 1, []
    f = [(fact(x) * fact(N - x)) ** 2 for x in range(d)]
    for L in range(d):
        p = fmpz_poly([(-1) ** k * math.comb(L, k) ** 2 for k in range(L + 1)])
        p *= fmpz_poly([math.comb(N - L, k) for k in range(N - L + 1)])
        den = fact(d + L) * fact(N - L)
        row = []
        for x in range(d):
            s = int(p[x])
            row.append(((s > 0) - (s < 0), fmpq(d * s * s * f[x], den)))
        C.append(row)
    return C


def u_list(d):
    return [(x + 1) * (d - 1 - x) for x in range(d)]     # u[N] = 0


def q_table(d):
    """Q[L][x] from the recurrence of the specification at x = 0..N-1."""
    N, u, Q = d - 1, u_list(d), []
    for L in range(d):
        lam, row = L * (L + 1), [fmpq(1)]
        for x in range(N):
            back = u[x - 1] * (row[x] - row[x - 1]) if x else 0
            row.append(row[x] - (lam * row[x] - back) / u[x])
        Q.append(row)
    return Q


def prod_list(top, n):
    """prod_{i<=L} (top-i)/(top+i) for L = 0..n: b_L (top=d), B_L (top=2d)."""
    out = [fmpq(1)]
    for i in range(1, n + 1):
        out.append(out[-1] * fmpq(top - i, top + i))
    return out


def delta_from_cg(C, norm=None):
    d, D = len(C), []
    for x in range(d):
        s = arb(0)
        for L in range(d):
            sg, sq = C[L][x]
            if sg:
                s += (2 * L + 1) * sg * arb(sq).sqrt()
        D.append(s / (norm or d))
    return D


def g_of(D):
    return [(-1) ** x * v for x, v in enumerate(D)]


def claimed_order(d):
    """Positions x of D_0 <= ... <= D_{d-1}: odd x increasing, even x decreasing."""
    return list(range(1, d, 2)) + list(range(0, d, 2))[::-1]


def partial_sums(D, order):
    """Y[n] = sum_{i<n} (1/d - D_i), n = 0..d."""
    Y, inv = [arb(0)], arb(fmpq(1, len(D)))
    for x in order:
        Y.append(Y[-1] + inv - D[x])
    return Y


def c_spec(d, n):
    return arb(fmpq(n * (d - n), d - 1)).sqrt()


def weights(d, b):
    return [(2 * L + 1) * arb(b[L]).sqrt() / d for L in range(d)]


def kappa(d, lam):
    r = arb(d * (d + 1) - lam).sqrt() - arb(d * (d - 1) - lam).sqrt()
    return r / (4 * d * d - r * r).sqrt()


def kappa_L(d, L):
    return 1 / (arb(d * d - L * L).sqrt() + arb(d * d - (L + 1) ** 2).sqrt())


# ---------------------------------------------------------------- exact checks
def chk_link(C, Q, b):
    """<j,j-x;L,0|j,j-x> = beta_L Q_L(x), as signs and squares, and the
    recurrence at the last point x = N."""
    d, u = len(C), u_list(len(C))
    for L in range(d):
        for x in range(d):
            q = Q[L][x]
            if C[L][x][0] != (q > 0) - (q < 0) or C[L][x][1] != b[L] * q * q:
                return (f"d={d} L={L} x={x}: certified false, CG sign {C[L][x][0]} "
                        f"square {C[L][x][1]}, beta^2 Q^2 = {b[L] * q * q}")
        if u[d - 2] * (Q[L][d - 1] - Q[L][d - 2]) != L * (L + 1) * Q[L][d - 1]:
            return f"d={d} L={L}: certified false, recurrence at x=N"


def chk_generic(C):
    """The table against the general form of Racah's formula, term by term."""
    d = len(C)
    return first(f"d={d} L={L} x={x}" for L in range(d) for x in range(d)
                 if C[L][x] != racah_cg(d - 1, d - 1 - 2 * x, 2 * L, 0, d - 1, d - 1 - 2 * x))


def chk_kappa(d, four=4):
    """kappa(lambda_L) = kappa_L exactly.  With s = sqrt(AB) (A = d^2-L^2,
    B = d^2-(L+1)^2) one has r^2 = p + q s, and since both sides are positive the
    claim is r^2 (A + B + 2s) = 4d^2 - r^2 in Z[s]/(s^2 - AB)."""
    for L in range(d):
        A, B, lam = d * d - L * L, d * d - (L + 1) ** 2, L * (L + 1)
        up, dn = d * (d + 1) - lam, d * (d - 1) - lam
        if up * dn != A * B:
            return f"d={d} L={L}: certified false, radicals differ"
        p, q = up + dn, -2
        if (p * (A + B) + 2 * q * A * B, 2 * p + q * (A + B)) != (four * d * d - p, -q):
            return f"d={d} L={L}: certified false"


def chk_T1(d, b, B, rhs=None):
    s = sum(((2 * L + 1) * b[L] / B[L] for L in range(d)), fmpq(0))
    r = fmpq(2 * d * d, d + 1) if rhs is None else rhs
    return None if s == r else f"d={d}: certified false, {float(s.p) / float(s.q):.12g} vs {r}"


def chk_T2(d, B, last=None):
    s = sum(((2 * L + 1) * B[L] for L in range(d)), fmpq(0))
    r = 2 * d - 3 * d * B[d if last is None else last]
    return None if s == r else f"d={d}: certified false, difference {s - r}"


def chk_T3(d, b, B, sense=1):
    return first(f"d={d} L={L}: certified false, B^2-b = {B[L] ** 2 - b[L]}"
                 for L in range(d) if sense * (B[L] ** 2 - b[L]) < 0)


# ---------------------------------------------------------------- ball checks
def chk_O(g):
    d = len(g)
    return first([positive(g[x] - g[x + 1], f"d={d} g({x})>g({x + 1})")
                  for x in range(d - 1)] + [positive(g[-1], f"d={d} g(N)>0")])


def chk_order(D, order):
    """The order written in the specification is the increasing one."""
    d = len(D)
    if sorted(order) != list(range(d)):
        return f"d={d}: certified false, not a permutation"
    return first(positive(D[order[i + 1]] - D[order[i]], f"d={d} D_{i + 1}>D_{i}")
                 for i in range(d - 1))


def chk_N(d, Y, c=c_spec, factor=1, Y1=None, ns=None):
    y = Y[1] if Y1 is None else Y1
    return first(positive(Y[n] - factor * y * c(d, n), f"d={d} n={n}")
                 for n in ns or range(2, d))


def chk_N_top(d, Y, g, c=c_spec):
    """Y_{d-1} - Y_1 c_{d-1} = g(0)-g(1)-2/d, Y_d = 0 and c_1 = 1."""
    return first((zero(Y[d - 1] - Y[1] * c(d, d - 1) - (g[0] - g[1] - arb(fmpq(2, d))),
                       f"d={d} n=d-1"), zero(Y[d], f"d={d} Y_d"),
                  zero(c(d, 1) - 1, f"d={d} c_1")))


def chk_S(D):
    d = len(D)
    return first((zero(sum(D, arb(0)) - 1, f"d={d} trace"),
                  zero(sum((v * v for v in D), arb(0)) - d, f"d={d} sum of squares")))


def chk_P3(d, g0, lo=None, hi=None):
    lo = arb(fmpq(2 * d, d + 1)) if lo is None else lo
    hi = 2 * arb(fmpq(d, d + 1)).sqrt() if hi is None else hi
    return first((nonneg(g0 - lo, f"d={d} lower"), nonneg(hi - g0, f"d={d} upper")))


def moment(w, k, f=lambda L: 1):
    return sum((w[L] * f(L) * (L * (L + 1)) ** k for L in range(len(w))), arb(0))


def chk_A1(d, g, w, N=None):
    return zero(g[0] + g[1] - moment(w, 1) / (N or d - 1), f"d={d}")


def chk_A2(d, g, w, k=kappa_L):
    return zero(g[0] - g[1] - moment(w, 1, lambda L: k(d, L)) / (d - 1), f"d={d}")


def chk_A3(d, g, w, shift=1):
    N = d - 1
    return zero(moment(w, 2) - N * (2 * N * (g[0] + g[1]) + 2 * (N - shift) * (g[1] + g[2])),
                f"d={d}")


def chk_J(d, g, w, sense=(1, 1, 1)):
    P, df, Lam = g[0] + g[1], g[0] - g[1], moment(w, 2) / moment(w, 1)
    lamN = d * (d - 1)
    k0, kN, k = kappa(d, 0), kappa(d, lamN), kappa(d, Lam)
    return first((nonneg(sense[0] * (df - P * k), f"d={d} lower bound"),
                  nonneg(sense[1] * (P * (k0 + (kN - k0) * Lam / lamN) - df), f"d={d} upper bound"),
                  nonneg(sense[2] * (k - 1 / (4 * d * d - 4 * Lam - 2).sqrt()),
                         f"d={d} bound on kappa(Lambda)")))


def chk_small(d, D):
    """The closed forms printed in the specification for d = 2 and d = 3."""
    if d == 2:
        ref = [(1 + arb(3).sqrt()) / 2, (1 - arb(3).sqrt()) / 2]
    else:
        t, h, z = arb(fmpq(1, 3)), 1 / arb(2).sqrt(), 5 / (3 * arb(10).sqrt())
        ref = [t + h + z, t - 2 * z, t - h + z]
    return first(zero(p - q, f"d={d} x={x}") for x, (p, q) in enumerate(zip(D, ref)))


def adaptive(test, start=PREC_START, top=PREC_MAX):
    """Run test() at growing precision until no outcome is 'undecided'."""
    ctx.prec = start
    while True:
        res = test()
        if not any(r and "undecided" in r for r in res.values()) or ctx.prec >= top:
            return res, ctx.prec
        ctx.prec *= 2


def ball_checks(d, C, b):
    D, w = delta_from_cg(C), weights(d, b)
    g, order = g_of(D), claimed_order(d)
    Y = partial_sums(D, order)
    out = {"O": chk_O(g), "sorted order": chk_order(D, order), "N": chk_N(d, Y),
           "N at n=d-1 is g(0)-g(1)>2/d": chk_N_top(d, Y, g), "S": chk_S(D),
           "P3": chk_P3(d, g[0]), "A1": chk_A1(d, g, w), "A2": chk_A2(d, g, w)}
    if d <= 3:
        out["closed forms d=2,3"] = chk_small(d, D)
    if d >= 3:
        out["A3"], out["J"] = chk_A3(d, g, w), chk_J(d, g, w)
    if d >= D0:
        out.update(part3(d, g, Y, w))
    return out


def part3(d, g, Y, w):
    P, Lam = g[0] + g[1], moment(w, 2) / moment(w, 1)
    return {
        "3 P>=4-6.654/d": nonneg(P - 4 + arb(Fr("6.654") / d), f"d={d}"),
        "3 g(1)>=2-4.654/d": nonneg(g[1] - 2 + arb(Fr("4.654") / d), f"d={d}"),
        "3 g(2)>=0.85": nonneg(g[2] - arb(Fr("0.85")), f"d={d}"),
        "3 Lambda>=3.4172d-4.8344": nonneg(Lam - arb(Fr("3.4172") * d - Fr("4.8344")), f"d={d}"),
        "3 Y_n>=min(n,d-n)(d-4)/(2(d+1))": first(
            nonneg(Y[n] - arb(fmpq(min(n, d - n) * (d - 4), 2 * (d + 1))), f"d={d} n={n}")
            for n in range(1, d)),
        "3 g(x)>=0.85, x<=7": first(nonneg(g[x] - arb(Fr("0.85")), f"d={d} x={x}")
                                    for x in range(8)),
        "3 g(x)>=0.63, x<=31": first(nonneg(g[x] - arb(Fr("0.63")), f"d={d} x={x}")
                                     for x in range(32))}


def chk_iv(C):
    """O, N and S again with mpmath intervals (no ball arithmetic)."""
    from mpmath import iv
    iv.prec, d, D = 256, len(C), []
    for x in range(d):
        s = iv.mpf(0)
        for L in range(d):
            sg, q = C[L][x]
            s += (2 * L + 1) * sg * iv.sqrt(iv.mpf(int(q.p)) / iv.mpf(int(q.q)))
        D.append(s / d)
    g = [(-1) ** x * v for x, v in enumerate(D)] + [iv.mpf(0)]
    for x in range(d):
        if not (g[x] - g[x + 1]).a > 0:
            return f"O d={d} x={x}"
    Y = [iv.mpf(0)]
    for x in claimed_order(d):
        Y.append(Y[-1] + iv.mpf(1) / d - D[x])
    for n in range(2, d):
        if not (Y[n] - Y[1] * iv.sqrt(iv.mpf(n * (d - n)) / (d - 1))).a > 0:
            return f"N d={d} n={n}"
    for r in (sum(D, iv.mpf(0)) - 1, sum((v * v for v in D), iv.mpf(0)) - d):
        if not (r.a <= 0 <= r.b and r.delta < iv.mpf(2) ** -64):
            return f"S d={d}"


# ---------------------------------------------------------------- per dimension
def run_d(d):
    t0 = time.time()
    C, Q, b, B = cg_table(d), q_table(d), prod_list(d, d), prod_list(2 * d, d)
    res = {"two definitions of Delta agree": chk_link(C, Q, b),
           "kappa(lambda_L)=kappa_L": chk_kappa(d), "T1": chk_T1(d, b, B),
           "T2": chk_T2(d, B), "T3": chk_T3(d, b, B)}
    if d <= D_GENERIC:
        res["table = general Racah formula"] = chk_generic(C)
    balls, prec = adaptive(lambda: ball_checks(d, C, b))
    res.update(balls)
    if d <= D_IV:
        res["O, N, S with mpmath intervals"] = chk_iv(C)
    ctx.prec = REPORT_PREC                                # values for the report
    D = delta_from_cg(C)
    g, Y = g_of(D), partial_sums(D, claimed_order(d))
    val = {"g0": g[0], "g1": g[1], "y0": Y[1],
           "top_pair_excess": (d - 1) * (d * (g[0] - g[1]) - 2)}
    val = {k: "0" if v.contains(0) else v.str(20, radius=False) for k, v in val.items()}
    val["min_ratio"] = val["min_ratio_at_n"] = None
    if d >= 3:
        q = {n: Y[n] / (Y[1] * c_spec(d, n)) for n in range(2, d)}
        m = min(q, key=lambda n: float(q[n]))
        if not all(q[m] < q[n] for n in q if n != m):     # certified, unique minimum
            res["position of the minimum certified"] = f"d={d}: undecided"
        val["min_ratio"], val["min_ratio_at_n"] = q[m].str(20, radius=False), m
    return d, res, val, prec, time.time() - t0


# ---------------------------------------------------------------- Part 2
def Fr(s):
    """Exact rational from a decimal string."""
    i, _, f = s.partition(".")
    return fmpq(int(i + f), 10 ** len(f))


CONST = dict(a="2.00002", b="0.6538", c="2.654", e="4.654", f="1.9844", h="0.85",
             i="1.4172", k="54.6752", l="69.3504", m="53.232", n="1.4432", o="6.654",
             p="0.63", q1=7, q2=31, r=17, last085=4)


def part2(d=D0, **change):
    """[(text, None or reason)]; every comparison is exact or decided in balls."""
    c = {**CONST, **change}
    v = {k: Fr(x) if isinstance(x, str) else x for k, x in c.items()}
    ctx.prec, out = 256, []

    def ge(text, x, y, strict=False):
        t = arb(x) - arb(y) if arb in (type(x), type(y)) else x - y
        ok = t > 0 if strict else t >= 0
        val = t.str(8) if isinstance(t, arb) else f"{int(t.p) / int(t.q):.8g}"
        bad = t <= 0 if strict else t < 0
        out.append((text, None if ok else ("certified false" if bad else "undecided")
                    + f", difference {val}"))

    def eq(text, x, y):
        out.append((text, None if x == y else f"certified false, {x} vs {y}"))

    def q(th):
        return d * (1 - th * th) / (4 - th * th)
    ge("4d/(2d^2-1) <= 2.00002/d", v["a"] / d, fmpq(4 * d, 2 * d * d - 1))
    ge("16/sqrt(599) <= 0.6538", v["b"], 16 / arb(2 * d - 1).sqrt())
    ge("2.00002+0.6538 <= 2.654", v["c"], v["a"] + v["b"])
    ge("2-4.654/300 >= 1.9844", 2 - v["e"] / d, v["f"])
    ge("(1.9844+0.85)/2 >= 1.4172", (v["f"] + v["h"]) / 2, v["i"])
    eq("16*3.4172 = 54.6752", 16 * (2 + v["i"]), v["k"])
    eq("16*4.8344-8 = 69.3504", 16 * Fr("4.8344") - 8, v["l"])
    eq("8*6.654 = 53.232", 8 * v["o"], v["m"])
    eq("54.6752-53.232 = 1.4432", v["k"] - v["m"], v["n"])
    ge("69.3504/1.4432 <= 300", fmpq(d), v["l"] / v["n"])
    ge("q(0.85) >= 7", q(v["h"]), fmpq(v["q1"]))
    ge("q(0.63) >= 31", q(v["p"]), fmpq(v["q2"]))
    ge("2(2d+1)(d+1)/(d(d-4)) < sqrt(17)", arb(v["r"]).sqrt(),
       fmpq(2 * (2 * d + 1) * (d + 1), d * (d - 4)), True)
    for m in range(2, 17):
        th, s = v["h"] if m <= v["last085"] else v["p"], arb(m).sqrt()
        ge(f"m={m}: theta >= 2/(sqrt(m)+1)", arb(th), 2 / (s + 1))
        ge(f"m={m}: (sqrt(m)+1)theta-(sqrt(m)+2)/300 >= 2", (s + 1) * arb(th) - (s + 2) / d, arb(2))
    return out


# ---------------------------------------------------------------- cross-checks
def sympy_cross():
    """Racah routine against sympy for all <j,m;L,M|j,m+M>, d <= 6."""
    from sympy import Rational, sign
    from sympy.physics.quantum.cg import CG
    n, h = 0, Rational(1, 2)
    for d in range(2, D_SYMPY + 1):
        tj = d - 1
        for L in range(d):
            for tm in range(-tj, tj + 1, 2):
                for M in range(-L, L + 1):
                    if abs(tm + 2 * M) > tj:
                        continue
                    ref = CG(tj * h, tm * h, L, M, tj * h, tm * h + M).doit()
                    sg, sq = racah_cg(tj, tm, 2 * L, 2 * M, tj, tm + 2 * M)
                    if sign(ref) != sg or ref ** 2 != Rational(int(sq.p), int(sq.q)):
                        return f"d={d} L={L} 2m={tm} M={M}", n
                    n += 1
    return None, n


def compare(rows, cert, tol=1e-10):
    """Values against certificate rows: list of failures, worst difference per key."""
    ref = {r["d"]: r for r in cert["rows"] + cert.get("extra_rows", [])}
    bad, worst, n = [], {}, 0
    if sorted(ref) != sorted(d for d, _ in rows):
        bad.append("the two ranges of d differ")
    for d, v in rows:
        if d not in ref:
            continue
        if v["min_ratio_at_n"] != ref[d].get("min_ratio_at_n"):
            bad.append(f"d={d} min_ratio_at_n: {v['min_ratio_at_n']} vs {ref[d].get('min_ratio_at_n')}")
        for k in ("min_ratio", "top_pair_excess", "g0", "g1", "y0"):
            x, y = v[k], ref[d].get(k)
            if x is None or y is None:
                if (x is None) != (y is None):
                    bad.append(f"d={d} {k}: {x} vs {y}")
                continue
            x, y, n = float(x), float(y), n + 1
            rel = abs(x - y) / (abs(x) or 1)              # absolute when the value is 0
            worst[k] = max(worst.get(k, (0.0, 0)), (rel, d))
            if not rel <= tol:
                bad.append(f"d={d} {k}: {x!r} vs {y!r}")
    return bad, worst, n


def find_certificate(path):
    rel = ("certificate.json", "../certificate.json", "../certificate/certificate.json",
           "../../certificate/certificate.json",
           "../../02_lavorazione/2026-12-24_certificato_v01/certificate.json")
    for p in [path] if path else [os.path.join(HERE, q) for q in rel]:
        if os.path.exists(p):
            with open(p, encoding="utf-8") as f:
                return json.load(f)


def table(rows):
    names, bad = list(dict.fromkeys(k for r in rows for k in r[1])), False
    for k in names:
        ds, f = [r[0] for r in rows if k in r[1]], [r[1][k] for r in rows if r[1].get(k)]
        bad |= bool(f)
        rng = f"d={min(ds)}..{max(ds)}" if len(ds) == max(ds) - min(ds) + 1 else f"d={ds}"
        print(f"  {k:36s} {rng:14s} "
              + (f"FAIL in {len(f)} dimensions, first: {f[0]}" if f else "PASS"))
    print(f"  precision used (bits): {sorted({r[3] for r in rows})}")
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dmax", type=int, default=299)
    ap.add_argument("--extra", type=int, nargs="*", default=[300, 340])
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--certificate")
    ap.add_argument("--no-compare", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    fail, n = sympy_cross()
    print(f"Racah formula vs sympy, d<={D_SYMPY}: {'FAIL ' + fail if fail else 'PASS'} "
          f"({n} coefficients)")
    with mp.Pool(a.jobs) as pool:
        todo = sorted(set(range(2, a.dmax + 1)) | set(a.extra), reverse=True)
        allrows = sorted(pool.imap_unordered(run_d, todo), key=lambda r: r[0])
    rows = [r for r in allrows if r[0] <= a.dmax]
    beyond = [r for r in allrows if r[0] > a.dmax]
    print(f"\nPART 1, d = 2..{a.dmax}")
    bad = table(rows) or bool(fail)
    print(f"\nPART 2, constants at d = {D0}")
    for text, r in part2():
        bad |= bool(r)
        print(f"  {text:52s} {'FAIL ' + r if r else 'PASS'}")
    if beyond:
        print(f"\nPART 3, d = {[r[0] for r in beyond]} (Part 1 and the bounds of Part 3)")
        bad |= table(beyond)

    print("\nFOR THE RECORD")
    ctx.prec = 256
    eq2 = chk_P3(2, (1 + arb(3).sqrt()) / 2)
    vals = [x.str(12, radius=False) for x in
            (arb(fmpq(4, 3)), (1 + arb(3).sqrt()) / 2, 2 * arb(fmpq(2, 3)).sqrt())]
    print(f"  P3 at d=2: {vals[0]} <= {vals[1]} <= {vals[2]}: "
          f"{'FAIL' if eq2 else 'both strict; the note that they are equalities is false'}")
    v = [(float(r[2]["min_ratio"]), r[0], r[2]["min_ratio_at_n"], r[2]["min_ratio"])
         for r in rows if r[0] >= 3]
    m = min(v)
    print(f"  smallest Y_n/(Y_1 c_n): {m[3]} at d={m[1]}, n={m[2]}")
    no = [(x[1], x[2]) for x in v if x[2] != x[1] - 1]
    print(f"  minimum not at n=d-1 (d, n): {no if no else 'never'}")
    print(f"  minimum at n=d-1 for every d>=6: {all(x[0] < 6 for x in no)}")
    ex = {r[0]: r[2]["top_pair_excess"] for r in allrows}
    for d in (50, 100, 200, 299, 300, 340):
        if d in ex:
            print(f"  (d-1)(d(g(0)-g(1))-2) at d={d}: {ex[d]}")
    seq = [float(ex[r[0]]) for r in rows]
    print(f"  the same over the range: min {min(seq):.12g} at d={rows[seq.index(min(seq))][0]}, "
          f"max {max(seq):.12g} at d={rows[seq.index(max(seq))][0]}")

    if a.no_compare:
        print("\nCERTIFICATE: comparison not requested")
    else:
        cert = find_certificate(a.certificate)
        if cert is None:
            print("\nCERTIFICATE: file not found, comparison NOT DONE")
            bad = True
        else:
            f, worst, n = compare([(r[0], r[2]) for r in allrows], cert)
            bad |= bool(f)
            print(f"\nCERTIFICATE: {n} floats, relative tolerance 1e-10, and the position n: "
                  + (f"FAIL, {len(f)} differences" if f else "PASS"))
            for t in f[:10]:
                print("  " + t)
            for k, (rel, d) in worst.items():
                print(f"  largest relative difference {k:16s} {rel:.1e} (d={d})")

    print("\n  d  min ratio               n  top pair excess         g(0)                    "
          "g(1)                    y_0")
    for d, _, v, _, _ in allrows:
        print(f"{d:3d}  {v['min_ratio'] or '-':22s} {v['min_ratio_at_n'] or '-':>3}  "
              + " ".join(f"{v[k]:23s}" for k in ("top_pair_excess", "g0", "g1", "y0")).rstrip())
    print(f"\nrun time {time.time() - t0:.0f} s wall with {a.jobs} processes, "
          f"{sum(r[4] for r in allrows):.0f} s CPU")
    print("OVERALL: " + ("FAIL" if bad else "PASS"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
