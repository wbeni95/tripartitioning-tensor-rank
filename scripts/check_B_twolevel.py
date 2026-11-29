"""CHECK B, two-level bound; written independently of check_A_twolevel.py (no shared code).

Different method: block triples are generated directly as sequences of local group types (not from the support of
P_d); the support size of each block is computed from local counts and cross-checked against a brute-force count of
colourings; probabilities are exact Fractions; logarithms come from Python's decimal module at 80 digits
(ln() is correctly rounded there, error <= 1 ulp), and the comparison carries an explicit error margin of 10^-60,
which dominates all accumulated rounding (fewer than 10^3 terms, each with error < 10^-75).
Usage: check_B_twolevel.py d x1 x2 target   (x1, x2, target rationals like 39/20)
"""
import decimal
import itertools
import math
import sys
from fractions import Fraction

decimal.getcontext().prec = 80
D = decimal.Decimal


def dec(fr):
    return D(fr.numerator) / D(fr.denominator)


def local_types():
    out = []
    for a in range(4):
        for b in range(4 - a):
            out.append((a, b, 3 - a - b))
    return out


def local_count(t):   # number of ways to split a 3-set into parts of sizes t
    return math.factorial(3) // (math.factorial(t[0]) * math.factorial(t[1]) * math.factorial(t[2]))


def main():
    d = int(sys.argv[1])
    x1, x2, target = Fraction(sys.argv[2]), Fraction(sys.argv[3]), Fraction(sys.argv[4])
    wt = {0: Fraction(1), 1: x1, 2: x2, 3: Fraction(1)}
    LT = local_types()
    seqs = [s for s in itertools.product(LT, repeat=d)
            if sum(t[0] for t in s) == d and sum(t[1] for t in s) == d]
    # brute-force cross-check of block sizes: count colourings of [3d] with each colour d times, by local type sequence
    cnt = {}
    for col in itertools.product(range(3), repeat=3 * d):
        if col.count(0) != d or col.count(1) != d:
            continue
        s = tuple(tuple(col[3 * g:3 * g + 3].count(c) for c in range(3)) for g in range(d))
        cnt[s] = cnt.get(s, 0) + 1
    assert set(cnt) == set(seqs)
    for s in seqs:
        assert cnt[s] == math.prod(local_count(t) for t in s)
    # distribution
    w = {s: math.prod(wt[t[0]] * wt[t[1]] * wt[t[2]] for t in s) for s in seqs}
    Z = sum(w.values())
    P = {s: v / Z for s, v in w.items()}
    # exponential family: P(s) * Z = phi(I) phi(J) phi(K), phi(I) = prod_g wt[I_g]   (checked literally)
    for s in seqs:
        I, J, K = (tuple(t[i] for t in s) for i in range(3))
        phi = lambda V: math.prod(wt[v] for v in V)
        assert P[s] * Z == phi(I) * phi(J) * phi(K)
    marg = [{} for _ in range(3)]
    for s, p in P.items():
        for i in range(3):
            key = tuple(t[i] for t in s)
            marg[i][key] = marg[i].get(key, 0) + p
    assert marg[0] == marg[1] == marg[2]
    ln2 = D(2).ln()
    H = sum(-dec(q) * dec(q).ln() for q in marg[0].values()) / ln2
    n_wire = sum(p * sum(1 for t in s if sorted(t) == [0, 1, 2]) for s, p in P.items())
    n_p1 = sum(p * sum(1 for t in s if t == (1, 1, 1)) for s, p in P.items())
    log2_3 = D(3).ln() / ln2
    val = H + dec(n_wire) * D(3) / D(4) * log2_3 + dec(n_p1) * (log2_3 + D(1) / D(12))
    tgt = dec(target).ln() / ln2
    margin = D(10) ** -60
    ok = val - margin > tgt + margin
    print(f"CHECK B two-level d={d} x1={x1} x2={x2}: block triples={len(seqs)} (sizes cross-checked by brute force),"
          f" exponential family OK, marginals equal; log2 V = {str(val)[:14]} > log2({target}) = {str(tgt)[:14]}: {ok}",
          flush=True)
    assert ok


if __name__ == "__main__":
    main()
