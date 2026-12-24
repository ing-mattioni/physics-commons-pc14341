# Independent check of PC-14341

**Outcome: every check of Parts 1, 2 and 3 passes. One remark in the specification (P3, d = 2) is false; nothing depends on it.**

## Method

- Written from the specification only. The certificate was opened after a complete run had produced all results; only the comparison code changed afterwards. The original verifier was never opened.
- Racah's formula, the Q_L recurrence and the ball-arithmetic scaffolding were adapted from an earlier independent program for PC-14342.
- Delta(x) is summed directly from the Clebsch–Gordan coefficients: Racah's closed formula, exact sign and exact rational square, then `arb` balls. Precision is doubled until every comparison is decided (192 or 384 bits sufficed).
- Cross-checks: the Racah routine against sympy (300 coefficients, d <= 6) and against its general term-by-term form (d <= 30); O, N, S repeated with mpmath intervals (d <= 40).

Run time: 35 s wall, 10 processes, 311 s CPU. Files: `check_independent.py`, `output.txt`, `selftest.py`, `selftest_output.txt`.

## Results

| Check | Range | Outcome |
|---|---|---|
| Two definitions of Delta agree (exact, every L and x) | 2..299, 300, 340 | PASS |
| kappa(lambda_L) = kappa_L (exact) | 2..299, 300, 340 | PASS |
| O; sorted order; S; P3; T (three parts); A1, A2 | 2..299, 300, 340 | PASS |
| N, and its form g(0)-g(1) > 2/d at n = d-1 | 2..299, 300, 340 (empty at d = 2) | PASS |
| A3, J (three inequalities) | 3..299, 300, 340 | PASS |
| Closed forms of Delta | 2, 3 | PASS |
| Part 2, all 43 comparisons | d = 300 | PASS |
| Part 3, all seven bounds | 300, 340 | PASS |

For the record:

- Smallest Y_n/(Y_1 c_n): 1.00001131850166 at (d, n) = (299, 298).
- The minimum is at n = d-1 for every d from 6 to 299 (and d = 3, 300, 340); at d = 4 and 5 it is at n = 2.
- (d-1)(d(g(0)-g(1))-2): 2.06790364726 (d = 50), 2.03182505464 (100), 2.01543995478 (200), 2.01022801238 (299).

## Certificate

1499 floats (d = 2..299, 300, 340) and all positions n agree. Every float is the same double; a second, separate parser gave the same count.

## Negative controls (47)

41 rejected at every d tested, 3 at some d, 3 not rejected. Those not fully rejected:

| Wrong input | Check N alone | Caught by |
|---|---|---|
| Unsorted eigenvalues | not rejected (Y_1 < 0, so N is empty of content) | sorted order, every d |
| c_n = sqrt(n(d-n)/d) | not rejected (smaller c_n, weaker claim) | identity at n = d-1, every d |
| beta_L replaced by b_L | not rejected (tested d = 3..16) | S and the two definitions, every d |
| Sorted by increasing modulus | rejected except d = 3 | sorted order, every d |
| y_0 = 2.1 in every Y_n | rejected only at d = 4, 5, 6 | Y_d = 0, every d |
| Factor 1.001 | rejected at d = 40, 64, 299; passes at d <= 24 | expected: the true margin is larger there |

At d = 299 the factor 1.001 fails only at n = 298; 1.0000114 fails and 1.0000113 passes. All 1459 single sign flips of a non-zero coefficient (d = 3..16) are rejected by S.

## Remarks on the specification

1. **False:** P3 says both bounds are equalities for d = 2. There g(0) = (1+sqrt 3)/2 = 1.36603, strictly between 4/3 and 1.63299. The inequality itself holds.
2. **Imprecise:** the stored `min_ratio` is called a lower bound, but as a rounded double it lies above the true ratio at 50 of 127 dimensions examined, by at most 1.1e-16. This is harmless against a margin of 1.1e-5.
3. **Not verifiable from the specification:** it does not state the theorem, nor why O and N imply it. Part 2 tests its constants only at d = 300, so their validity for d > 300 rests on the written proof.
4. **Limit of the method:** S and A are shown as residual balls containing 0 with radius below 2^-64, not as exact identities.

## Note added after the report

The remarks on the specification are addressed in the published `spec.md`: the wrong remark on P3 at d = 2 is removed, the meaning of `min_ratio` is stated, S and A are described as numerical confirmations, and the link between check N and the theorem (for every level w) is pointed to in `proof.md`, Lemma 1. The program was not changed.
