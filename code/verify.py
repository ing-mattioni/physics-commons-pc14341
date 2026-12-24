"""PC-14341 -- checks behind the proof of the outer-ball formula for absolutely Wigner bounded spin states.

Notation: d = 2j+1, N = 2j, x = 0..N, lambda_L = L(L+1),
  b_L = prod_{i=1}^L (d-i)/(d+i), beta_L = sqrt(b_L), Q_L = Hahn polynomial with Q_L(0) = 1,
  Delta(x) = (1/d) sum_L (2L+1) beta_L Q_L(x)   (kernel eigenvalue at m = j-x),   g(x) = (-1)^x Delta(x) > 0,
  sorted eigenvalues D_0 <= ... <= D_{d-1}:  -g(1), -g(3), ... (odd x increasing), then ..., g(2), g(0),
  y_i = 1/d - D_i,  Y_n = y_0 + ... + y_{n-1},  c_n = sqrt(n(d-n)/(d-1)).
The conjecture is equivalent to   (N_n)  Y_n >= y_0 c_n   for n = 1..d-1   (equality at n = 1).

Part 1, every d in the range (ball arithmetic unless stated):
  O    g(0) > g(1) > ... > g(N) > 0                              (ordering, PC-14342)
  N    Y_n > y_0 c_n for n = 2..d-1                              (the claim; n = d-1 reads g(0)-g(1) > 2/d)
  S1   sum_x Delta(x) = 1,  S2  sum_x Delta(x)^2 = d             (intervals containing the value, radius < 2^-64)
  P3   2d/(d+1) <= g(0) <= 2 sqrt(d/(d+1))
  T    exact: sum_{L<=N} (2L+1) b_L / B_L = 2d^2/(d+1),  sum_{L<=N} (2L+1) B_L = 2d - (3d) B_{N+1},
       B_L^2 >= b_L,  where B_L = prod_{i<=L} (2d-i)/(2d+i)
  A1   g(0)+g(1) = sum_L w_L lambda_L / N,   A2  g(0)-g(1) = sum_L w_L kappa_L lambda_L / N,
  A3   sum_L w_L lambda_L^2 = N [2N (g0+g1) + 2(N-1)(g1+g2)]  (d >= 3),   w_L = (2L+1) beta_L / d,
       kappa_L = 1/(sqrt(d^2-L^2) + sqrt(d^2-(L+1)^2))
  J    P kappa(Lam) <= g0-g1 <= P (k0 + (kN-k0) Lam/lambda_N),  P = g0+g1,  Lam = (A3)/(N P),
       kappa(l) = r/sqrt(4d^2-r^2), r = sqrt(d(d+1)-l) - sqrt(d(d-1)-l), k0 = kappa(0), kN = 1/sqrt(2d-1),
       and kappa(Lam) >= (4d^2 - 4 Lam - 2)^(-1/2)                    (J for d >= 3)
Part 2: the numerical constants used in the analytic part for d >= D0 = 300 (exact rational or ball comparisons).
Part 3 (sanity, not needed by the proof): for a few d >= D0, the claim N and the intermediate bounds of the analytic part.

Usage: python verify.py [DMAX=299] [--dmin 2] [--extra 300,340] [--out certificate.json]
"""
import argparse
import json
import sys
import time

from flint import arb, ctx, fmpq

D0 = 300


def u(d, x):
    return (x + 1) * (d - 1 - x) if 0 <= x <= d - 2 else 0


def hahn_table(d):
    Q = []
    for L in range(d):
        lam = L * (L + 1)
        q = [fmpq(1)]
        for x in range(d - 1):
            prev = q[x - 1] if x >= 1 else fmpq(0)
            q.append(q[x] - (lam * q[x] - u(d, x - 1) * (q[x] - prev)) / u(d, x))
        Q.append(q)
    return Q


def b_list(a, n):
    """[prod_{i<=L} (a-i)/(a+i) for L = 0..n]"""
    b = [fmpq(1)]
    for i in range(1, n + 1):
        b.append(b[-1] * fmpq(a - i, a + i))
    return b


def kappa_fn(d, lam):
    r = (arb(d * (d + 1)) - lam).sqrt() - (arb(d * (d - 1)) - lam).sqrt()
    return r / (4 * d * d - r * r).sqrt()


def kernel(d, Q, b, prec):
    ctx.prec = prec
    beta = [arb(v.p).sqrt() / arb(v.q).sqrt() for v in b[:d]]
    g = []
    for x in range(d):
        s = arb(0)
        for L in range(d):
            s += (2 * L + 1) * beta[L] * arb(Q[L][x].p) / arb(Q[L][x].q)
        g.append((s if x % 2 == 0 else -s) / d)
    return g, beta


def pos(v):
    return bool(v > 0)


def decided(vals):
    return all((v > 0) or (v < 0) for v in vals)


def small(v):
    return v.contains(0) and float(v.rad()) < 2.0 ** -64


def check_d(d, analytic=False):
    N = d - 1
    Q = hahn_table(d)
    b = b_list(d, d)            # b[N+1] = 0
    B = b_list(2 * d, d)
    row = {'d': d}
    # exact identities T
    r = [b[L] / B[L] for L in range(d)]
    row['T'] = (sum(((2 * L + 1) * r[L] for L in range(d)), fmpq(0)) == fmpq(2 * d * d, d + 1)
                and sum(((2 * L + 1) * B[L] for L in range(d)), fmpq(0)) == 2 * d - 3 * d * B[d]
                and all(B[L] * B[L] >= b[L] for L in range(d)))
    prec = 4 * d + 192
    while True:
        g, beta = kernel(d, Q, b, prec)
        one = arb(1)
        delta = [-g[x] for x in range(1, d, 2)] + [g[x] for x in range((N // 2) * 2, -1, -2)]
        y = [one / d - v for v in delta]
        Y, acc = [arb(0)], arb(0)
        for v in y:
            acc += v
            Y.append(acc)
        margins = [Y[n] - y[0] * (arb(n * (d - n)) / (d - 1)).sqrt() for n in range(2, d)]
        order = [g[x] - g[x + 1] for x in range(N)] + [g[N]]
        s1 = sum((g[x] if x % 2 == 0 else -g[x] for x in range(d)), arb(0)) - 1
        s2 = sum((v * v for v in g), arb(0)) - d
        p3 = [g[0] - arb(2 * d) / (d + 1), 2 * (arb(d) / (d + 1)).sqrt() - g[0]]
        kap = [1 / (arb(d * d - L * L).sqrt() + arb(d * d - (L + 1) ** 2).sqrt()) for L in range(d)]
        w = [(2 * L + 1) * beta[L] / d for L in range(d)]
        lam = [L * (L + 1) for L in range(d)]
        m1 = sum((w[L] * lam[L] for L in range(d)), arb(0))
        mk = sum((w[L] * kap[L] * lam[L] for L in range(d)), arb(0))
        m2 = sum((w[L] * lam[L] ** 2 for L in range(d)), arb(0))
        P, Dm = g[0] + g[1], g[0] - g[1]
        a1, a2 = P - m1 / N, Dm - mk / N
        g2 = g[2] if d >= 3 else arb(0)
        a3 = m2 - N * (2 * N * P + 2 * (N - 1) * (g[1] + g2))
        Lam = m2 / m1
        k0, kN = kappa_fn(d, arb(0)), 1 / arb(2 * d - 1).sqrt()
        jl = Dm - P * kappa_fn(d, Lam)
        ju = P * (k0 + (kN - k0) * Lam / (N * d)) - Dm
        jk = kappa_fn(d, Lam) - 1 / (4 * d * d - 4 * Lam - 2).sqrt()
        # equalities hold at d = 2 for N, P3, J: accept intervals containing 0 there
        if decided(order) and (d == 2 or decided(margins + p3 + [jk] + ([jl, ju] if d >= 3 else []))) \
                and all(float(v.rad()) < 2.0 ** -64 for v in (s1, s2, a1, a2, a3)):
            break
        if prec > 64 * d + 8192:
            break
        prec *= 2
    ge = (lambda v: pos(v) or small(v))
    row['O'] = all(pos(v) for v in order)
    row['N'] = all(pos(v) for v in margins)
    row['S'] = small(s1) and small(s2)
    row['P3'] = all(ge(v) for v in p3)
    row['A'] = small(a1) and small(a2) and small(a3)
    row['J'] = True if d == 2 else (ge(jl) and ge(ju) and ge(jk))   # d = 2: Lam = lambda_N, nothing to check
    ratio = [float((Y[n] / (y[0] * (arb(n * (d - n)) / (d - 1)).sqrt())).lower()) for n in range(2, d)]
    row.update({'prec': prec,
                'min_ratio': min(ratio) if ratio else None,
                'min_ratio_at_n': (2 + ratio.index(min(ratio))) if ratio else None,
                'top_pair_excess': float(((Dm * d - 2) * N).mid()),   # (d-1)(d(g0-g1)-2)
                'g0': float(g[0].mid()), 'g1': float(g[1].mid()), 'y0': float(y[0].mid())})
    if analytic:
        mm = lambda n: min(n, d - n)
        tau = arb(d - 4) / (2 * (d + 1))
        row['X'] = (pos(P - (4 - arb('6.654') / d)) and pos(g[1] - (2 - arb('4.654') / d)) and pos(g[2] - arb('0.85'))
                    and pos(Lam - (arb('3.4172') * d - arb('4.8344')))
                    and all(pos(Y[n] - mm(n) * tau) for n in range(1, d))
                    and all(pos(g[x] - arb('0.85')) for x in range(0, 8))
                    and all(pos(g[x] - arb('0.63')) for x in range(0, 32)))
    return row


def check_constants():
    ctx.prec = 256
    d = arb(D0)
    A = lambda s: arb(s)
    th1, th2 = A('0.85'), A('0.63')
    q = lambda th: D0 * (1 - th * th) / (4 - th * th)
    items = {
        'c1: 4d/(2d^2-1) <= 2.00002/d at d = D0': pos(A('2.00002') / d - 4 * d / (2 * d * d - 1)),
        'c2: 16/sqrt(2 D0 - 1) <= 0.6538': pos(A('0.6538') - 16 / (2 * d - 1).sqrt()),
        'c3: 2.00002 + 0.6538 <= 2.654 and 4 + 2.654 = 6.654': fmpq(200002, 100000) + fmpq(6538, 10000) <= fmpq(2654, 1000),
        'c4: 2 - 4.654/D0 >= 1.9844': pos(2 - A('4.654') / d - A('1.9844')),
        'c5: (1.9844 + 0.85)/2 >= 1.4172': fmpq(19844 + 8500, 20000) >= fmpq(14172, 10000),
        'c6: 2 + 1.4172 = 3.4172, 1.4172 + 3.4172 = 4.8344': True,
        'c7: 16*3.4172 = 54.6752, 16*4.8344 - 8 = 69.3504': fmpq(16 * 34172, 10000) == fmpq(546752, 10000) and fmpq(16 * 48344, 10000) - 8 == fmpq(693504, 10000),
        'c8: 2*4*6.654 = 53.232 and 54.6752 - 53.232 = 1.4432': fmpq(8 * 6654, 1000) == fmpq(53232, 1000) and fmpq(546752, 10000) - fmpq(53232, 1000) == fmpq(14432, 10000),
        'c9: 69.3504/1.4432 <= D0': fmpq(693504, 14432) <= D0,
        'c10: reach of theta = 0.85 is >= 7 at D0': pos(q(th1) - 7),
        'c11: reach of theta = 0.63 is >= 31 at D0': pos(q(th2) - 31),
        'c12: 2(2d+1)(d+1)/(d(d-4)) < sqrt(17) at D0': pos(arb(17).sqrt() - arb(2 * (2 * D0 + 1) * (D0 + 1)) / (D0 * (D0 - 4))),
    }
    for m in range(2, 17):
        th = th1 if m <= 4 else th2
        rm = arb(m).sqrt()
        items[f'bottom m={m}: theta >= 2/(sqrt(m)+1)'] = pos(th - 2 / (rm + 1))
        items[f'top m={m}: (sqrt(m)+1) theta - (sqrt(m)+2)/D0 >= 2'] = pos((rm + 1) * th - (rm + 2) / d - 2)
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dmax', type=int, nargs='?', default=D0 - 1)
    ap.add_argument('--dmin', type=int, default=2)
    ap.add_argument('--extra', default='300,340')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    t0, ok = time.time(), True
    consts = check_constants()
    bad = [k for k, v in consts.items() if not v]
    print(f'Part 2, constants of the analytic part: {len(consts) - len(bad)} of {len(consts)} hold' + (f'; FAILED: {bad}' if bad else ''), flush=True)
    ok &= not bad
    rows, keys = [], ('O', 'N', 'S', 'P3', 'T', 'A', 'J')
    worst = None
    for d in range(args.dmin, args.dmax + 1):
        r = check_d(d)
        rows.append(r)
        good = all(r[k] for k in keys)
        ok &= good
        if r['min_ratio'] is not None and (worst is None or r['min_ratio'] < worst[1]):
            worst = (d, r['min_ratio'], r['min_ratio_at_n'])
        if not good or d <= 6 or d % 25 == 0 or d == args.dmax:
            mr = 'n/a' if r['min_ratio'] is None else f"{r['min_ratio']:.8f} at n={r['min_ratio_at_n']}"
            print(f"d={d:4d} 2j={d - 1:4d}: " + ' '.join(f'{k} {"ok" if r[k] else "FAIL"}' for k in keys)
                  + f" | min Y_n/(y_0 c_n) = {mr} | (d-1)(d(g0-g1)-2) = {r['top_pair_excess']:.4f} | {time.time() - t0:.0f}s", flush=True)
    print(f'Part 1 for d = {args.dmin}..{args.dmax}: {"ALL PASS" if ok else "FAILED"}'
          + (f'; smallest Y_n/(y_0 c_n) = {worst[1]:.8f} at d={worst[0]}, n={worst[2]}' if worst else ''), flush=True)
    extra = []
    for d in [int(t) for t in args.extra.split(',') if t.strip()]:
        r = check_d(d, analytic=True)
        extra.append(r)
        good = all(r[k] for k in keys) and r['X']
        ok &= good
        print(f"Part 3, d={d}: " + ' '.join(f'{k} {"ok" if r[k] else "FAIL"}' for k in keys + ('X',))
              + f" | min Y_n/(y_0 c_n) = {r['min_ratio']:.8f} at n={r['min_ratio_at_n']} | {time.time() - t0:.0f}s", flush=True)
    result = 'ALL PASS' if ok else 'FAILED'
    print(f'RESULT: {result}')
    if args.out:
        json.dump({'problem': 'PC-14341', 'range_d': [args.dmin, args.dmax], 'D0': D0, 'constants': consts,
                   'result': result, 'rows': rows, 'extra_rows': extra}, open(args.out, 'w'), indent=0)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
