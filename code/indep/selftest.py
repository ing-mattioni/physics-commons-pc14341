"""Negative controls for check_independent.py: each control feeds a deliberately
wrong object or statement to the same check functions and records the outcome.

A control counts as rejected at d only when the check answers "certified false"
(an undecided comparison is not a rejection).  Controls that are rejected at some
d only, or nowhere, are printed as such.  Usage: python selftest.py
"""
import copy
import sys

from flint import arb, ctx, fmpq

sys.dont_write_bytecode = True
import check_independent as ci                                  # noqa: E402

SMALL, LARGE = list(range(3, 17)), [24, 40, 64, 299]
PREC = 512
LOG = []


class Data:
    def __init__(self, d):
        ctx.prec = PREC
        self.d, self.C, self.Q = d, ci.cg_table(d), ci.q_table(d)
        self.b, self.B = ci.prod_list(d, d), ci.prod_list(2 * d, d)
        self.D, self.w = ci.delta_from_cg(self.C), ci.weights(d, self.b)
        self.g, self.order = ci.g_of(self.D), ci.claimed_order(d)
        self.Y = ci.partial_sums(self.D, self.order)


def control(name, test, ds, note=""):
    """test(data) -> None or reason; prints where the wrong claim is rejected."""
    ctx.prec = PREC
    res = {d: test(DATA[d]) for d in ds}
    rej = [d for d in ds if res[d] and "certified false" in res[d]]
    und = [d for d in ds if res[d] and "undecided" in res[d]]
    acc = [d for d in ds if not res[d]]
    status = ("REJECTED" if len(rej) == len(ds) else
              "PARTLY REJECTED" if rej else "NOT REJECTED")
    LOG.append((status, name))
    print(f"[{status}] {name}" + (f" -- {note}" if note else ""))
    print(f"    rejected at {len(rej)}/{len(ds)} d" + (f", not at d={acc}" if acc else "")
          + (f", undecided at d={und}" if und else ""))
    if rej:
        print(f"    e.g. {res[rej[0]][:150]}")


def positive_control():
    bad = []
    for d, z in DATA.items():
        out = ci.ball_checks(d, z.C, z.b)
        out.update(link=ci.chk_link(z.C, z.Q, z.b), kappa=ci.chk_kappa(d),
                   T1=ci.chk_T1(d, z.b, z.B), T2=ci.chk_T2(d, z.B), T3=ci.chk_T3(d, z.b, z.B))
        bad += [(d, k, v) for k, v in out.items() if v]
    print(f"[{'FAIL' if bad else 'PASS'}] unmodified claims pass at d={list(DATA)} {bad or ''}\n")
    return not bad


def N_with(order):
    return lambda z: ci.chk_N(z.d, ci.partial_sums(z.D, order(z.d)))


def shifted(z):
    """y_0 = 2.1 in every partial sum, Y_1 included."""
    s = arb(ci.Fr("2.1")) - z.Y[1]
    return [z.Y[0]] + [v + s for v in z.Y[1:]]


def signs(C, f):
    return [[(f(L, x) * s, q) for x, (s, q) in enumerate(r)] for L, r in enumerate(C)]


def sign_flips():
    """Every non-zero coefficient flipped, one at a time, d = 3..16."""
    n, miss = 0, {"definitions of Delta": 0, "S": 0, "O": 0, "N": 0}
    for d in SMALL:
        z = DATA[d]
        for L in range(d):
            for x in range(d):
                if not z.C[L][x][0]:
                    continue
                n += 1
                C = signs(z.C, lambda l, y: -1 if (l, y) == (L, x) else 1)
                D = ci.delta_from_cg(C)
                res = {"definitions of Delta": ci.chk_link(C, z.Q, z.b), "S": ci.chk_S(D),
                       "O": ci.chk_O(ci.g_of(D)),
                       "N": ci.chk_N(d, ci.partial_sums(D, z.order))}
                for k, r in res.items():
                    miss[k] += not (r and "certified false" in r)
    ok = not (miss["S"] or miss["definitions of Delta"])
    LOG.append(("REJECTED" if ok else "NOT REJECTED", "one CG sign flipped"))
    print(f"[{LOG[-1][0]}] one Clebsch-Gordan sign flipped, all {n} single flips, d=3..16")
    print("    flips not rejected, by check: " + ", ".join(f"{k} {v}" for k, v in miss.items()))


def part2_control(name, **change):
    bad = [f"{t}: {r}" for t, r in ci.part2(**change) if r]
    ok = any("certified false" in b for b in bad)
    LOG.append(("REJECTED" if ok else "NOT REJECTED", name))
    print(f"[{LOG[-1][0]}] Part 2, {name}" + (f"\n    {bad[0]}" if bad else ""))


def compare_control():
    v = {"g0": "1.5", "g1": "0.7", "y0": "1.1", "top_pair_excess": "2", "min_ratio": "1.1",
         "min_ratio_at_n": 2}
    good = {"rows": [{"d": 3, **{k: x if k.endswith("n") else float(x) for k, x in v.items()}}]}
    res = [not ci.compare([(3, v)], good)[0]]
    for k in v:
        c = copy.deepcopy(good)
        c["rows"][0][k] = 1 if k == "min_ratio_at_n" else c["rows"][0][k] * (1 + 1e-9)
        res.append(bool(ci.compare([(3, v)], c)[0]))
    ok = all(res)
    LOG.append(("REJECTED" if ok else "NOT REJECTED", "certificate row altered by 1e-9"))
    print(f"[{LOG[-1][0]}] certificate values altered by 1e-9 (each key), or n altered")


def main():
    if not positive_control():
        return 1
    A, B, Z = SMALL + LARGE, SMALL, DATA
    print("Order of the eigenvalues")
    natural, modulus = (lambda d: list(range(d))), (lambda d: list(range(d))[::-1])
    control("unsorted (x = 0,1,2,...), check 'sorted order'",
            lambda z: ci.chk_order(z.D, natural(z.d)), A)
    control("unsorted (x = 0,1,2,...), check N", N_with(natural), A)
    control("sorted by increasing modulus, check 'sorted order'",
            lambda z: ci.chk_order(z.D, modulus(z.d)), A)
    control("sorted by increasing modulus, check N", N_with(modulus), A)
    print("\nClaim N")
    low = lambda d, n: arb(fmpq(n * (d - n), d)).sqrt()
    control("c_n = sqrt(n(d-n)/d), check N", lambda z: ci.chk_N(z.d, z.Y, c=low), A,
            "smaller than the true c_n, so N becomes weaker")
    control("c_n = sqrt(n(d-n)/d), check 'N at n=d-1 is g(0)-g(1)>2/d'",
            lambda z: ci.chk_N_top(z.d, z.Y, z.g, c=low), A)
    control("c_n = sqrt(n), check N",
            lambda z: ci.chk_N(z.d, z.Y, c=lambda d, n: arb(n).sqrt()), A)
    control("y_0 = 2.1 on the right-hand side, check N",
            lambda z: ci.chk_N(z.d, z.Y, Y1=arb(ci.Fr("2.1"))), A)
    control("y_0 = 2.1 in every Y_n, check N", lambda z: ci.chk_N(z.d, shifted(z)), A,
            "at n=d-1 both sides move together")
    control("y_0 = 2.1 in every Y_n, check Y_d = 0",
            lambda z: ci.chk_N_top(z.d, shifted(z), z.g), A)
    k = ci.Fr("1.001")
    control("factor 1.001, n = d-1 only, d = 299",
            lambda z: ci.chk_N(z.d, z.Y, factor=k, ns=[z.d - 1]), [299])
    z = Z[299]
    print("    all n rejected with 1.001 at d=299:",
          [n for n in range(2, 299) if ci.chk_N(299, z.Y, factor=k, ns=[n])])
    control("factor 1.001, all n", lambda z: ci.chk_N(z.d, z.Y, factor=k), A,
            "for small d the true margin is larger than 0.001")
    control("factor 1.0000114, d = 299", lambda z: ci.chk_N(z.d, z.Y, factor=ci.Fr("1.0000114")),
            [299])
    r = ci.chk_N(299, z.Y, factor=ci.Fr("1.0000113"))
    print(f"    sharpness: factor 1.0000113 at d=299 {'is rejected: ' + r if r else 'still passes'}")
    print("\nDefinition of Delta")
    sq = lambda z: [v * v for v in z.b]
    control("beta_L replaced by b_L, check of the two definitions",
            lambda z: ci.chk_link(z.C, z.Q, sq(z)), B)

    def D_wrong(z):
        w = ci.weights(z.d, sq(z))
        return [sum((w[L] * arb(z.Q[L][x]) for L in range(z.d)), arb(0)) for x in range(z.d)]
    control("beta_L replaced by b_L, check S", lambda z: ci.chk_S(D_wrong(z)), B)
    control("beta_L replaced by b_L in w_L, check A1",
            lambda z: ci.chk_A1(z.d, z.g, ci.weights(z.d, sq(z))), A)
    control("beta_L replaced by b_L, check N",
            lambda z: ci.chk_N(z.d, ci.partial_sums(D_wrong(z), z.order)), B)
    control("signs of the CG coefficients dropped, check S",
            lambda z: ci.chk_S(ci.delta_from_cg(signs(z.C, lambda L, x: z.C[L][x][0]))), A)
    control("prefactor 1/(d+1) instead of 1/d, check S",
            lambda z: ci.chk_S(ci.delta_from_cg(z.C, norm=z.d + 1)), A)
    sign_flips()
    control("g without the sign (-1)^x, check O", lambda z: ci.chk_O(z.D), A)
    control("g(1) and g(2) exchanged, check O",
            lambda z: ci.chk_O([z.g[0], z.g[2], z.g[1]] + z.g[3:]), A)
    control("lower bound 2 in P3", lambda z: ci.chk_P3(z.d, z.g[0], lo=arb(2)), A)
    control("upper bound 2d/(d+1) in P3",
            lambda z: ci.chk_P3(z.d, z.g[0], hi=arb(fmpq(2 * z.d, z.d + 1))), A)
    print("\nIdentities T and A, kappa")
    control("T1 with right-hand side 2d^2/(d+2)",
            lambda z: ci.chk_T1(z.d, z.b, z.B, rhs=fmpq(2 * z.d ** 2, z.d + 2)), A)
    control("T2 with B_N instead of B_{N+1}", lambda z: ci.chk_T2(z.d, z.B, last=z.d - 1), A)
    control("T3 reversed", lambda z: ci.chk_T3(z.d, z.b, z.B, sense=-1), A)
    control("T3 with B_L^4 >= b_L", lambda z: ci.chk_T3(z.d, z.b, [v * v for v in z.B]), A)
    control("A1 with 1/d instead of 1/N", lambda z: ci.chk_A1(z.d, z.g, z.w, N=z.d), A)
    control("A2 with kappa_0 instead of kappa_L",
            lambda z: ci.chk_A2(z.d, z.g, z.w, k=lambda d, L: ci.kappa_L(d, 0)), A)
    control("A3 with 2N(g(1)+g(2)) instead of 2(N-1)(g(1)+g(2))",
            lambda z: ci.chk_A3(z.d, z.g, z.w, shift=0), A)
    control("kappa with 5d^2 instead of 4d^2", lambda z: ci.chk_kappa(z.d, four=5), A)
    print("\nInequality J")
    control("lower (Jensen) bound reversed", lambda z: ci.chk_J(z.d, z.g, z.w, (-1, 1, 1)), A)
    control("upper (secant) bound reversed", lambda z: ci.chk_J(z.d, z.g, z.w, (1, -1, 1)), A)
    control("bound on kappa(Lambda) reversed", lambda z: ci.chk_J(z.d, z.g, z.w, (1, 1, -1)), A)
    print("\nConstants, Part 3, certificate")
    part2_control("2.00002 -> 2.00001", a="2.00001")
    part2_control("0.6538 -> 0.6537", b="0.6537")
    part2_control("2.654 -> 2.6538", c="2.6538")
    part2_control("1.9844 -> 1.9845", f="1.9845")
    part2_control("1.4432 -> 1.4433", n="1.4433")
    part2_control("sqrt(17) -> sqrt(16.5)", r=arb(33) / 2)
    part2_control("reach 31 -> 51 for theta = 0.63", q2=51)
    part2_control("theta = 0.63 already at m = 4", last085=3)
    part2_control("theta = 0.61 instead of 0.63", p="0.61")
    ctx.prec = PREC
    d = 300
    C, b = ci.cg_table(d), ci.prod_list(d, d)
    g = ci.g_of(ci.delta_from_cg(C))
    for name, t in (("P >= 4-4/d at d=300", g[0] + g[1] - 4 + arb(fmpq(4, d))),
                    ("g(1) >= 2-3/d at d=300", g[1] - 2 + arb(fmpq(3, d)))):
        r = ci.nonneg(t, name)
        LOG.append(("REJECTED" if r and "certified false" in r else "NOT REJECTED", name))
        print(f"[{LOG[-1][0]}] Part 3, {r or name}")
    compare_control()

    print("\nSUMMARY")
    for s in ("REJECTED", "PARTLY REJECTED", "NOT REJECTED"):
        names = [n for t, n in LOG if t == s]
        print(f"{s}: {len(names)}")
        if s != "REJECTED":
            for n in names:
                print(f"    {n}")
    print("Remark on the specification: P3 at d=2 as an equality, lower side: "
          + str(ci.zero(ci.delta_from_cg(ci.cg_table(2))[0] - arb(fmpq(4, 3)), "g(0)=2d/(d+1)")))
    print("Remark on the specification: P3 at d=2 as an equality, upper side: "
          + str(ci.zero(ci.delta_from_cg(ci.cg_table(2))[0] - 2 * arb(fmpq(2, 3)).sqrt(),
                        "g(0)=2sqrt(d/(d+1))")))
    return 0


if __name__ == "__main__":
    DATA = {d: Data(d) for d in SMALL + LARGE}
    sys.exit(main())
