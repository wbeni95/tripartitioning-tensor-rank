"""CHECK A, two-level bound (exact Fractions + rigorous rational enclosures of logarithms; no floating point decides).

P_d with d groups of 3 elements {3g, 3g+1, 3g+2}. Group type t = (a,b,c) = (|A cap g|, |B cap g|, |C cap g|).
Block triple s = (t_g)_g with sum_g a_g = sum_g b_g = d. P(s) proportional to prod_g x[a_g] x[b_g] x[c_g]
(x[0] = x[3] = 1, x[1], x[2] rational inputs): an exponential family in the three marginals, so Gamma(P) = 0.
Lower bound (at omega = 9/4, tau = 3/4):
   log2 V = H(Q) + E[#(2,1,0)-type groups] * (3/4) log2 3 + E[#(1,1,1) groups] * (log2 3 + 1/12)
Also verifies: per-group subtensors ((2,1,0)-type = wire of dimension 3; (1,1,1) = P_1; (3,0,0) = unit) by direct
enumeration of the support of P_d, and that the three marginals are equal as functions of the block vector.
Usage: check_A_twolevel.py d x1_num/x1_den x2_num/x2_den target
"""
import itertools
import math
import sys
from fractions import Fraction

PREC = Fraction(1, 2 ** 120)


def ln_enclosure(y, terms=400):
    """rigorous [lo, hi] for ln y, y rational in [1, 2]: ln y = 2 sum_{k odd} z^k / k, z = (y-1)/(y+1) in [0, 1/3]."""
    assert 1 <= y <= 2
    z = (y - 1) / (y + 1)
    s = Fraction(0)
    zk = z
    z2 = z * z
    k = 1
    while k < 2 * terms:
        s += zk / k
        zk *= z2
        k += 2
        # keep denominators bounded: round down s (lower bound stays a lower bound)
        s = Fraction(math.floor(s / PREC)) * PREC
    lo = 2 * s
    # tail bound: sum_{j>=k} z^j/j <= z^k / (k (1 - z^2)); plus the rounding losses (<= terms * PREC)
    tail = 2 * (zk / (k * (1 - z2))) + 2 * terms * PREC
    return lo, lo + tail


def log2_enclosure(r):
    r = Fraction(r)
    assert r > 0
    e = 0
    while r >= 2:
        r /= 2
        e += 1
    while r < 1:
        r *= 2
        e -= 1
    lo, hi = ln_enclosure(r)
    l2lo, l2hi = ln_enclosure(Fraction(2))
    return e + lo / l2hi, e + hi / l2lo


def main():
    d = int(sys.argv[1])
    x1, x2 = Fraction(sys.argv[2]), Fraction(sys.argv[3])
    target = Fraction(sys.argv[4])
    x = {0: Fraction(1), 1: x1, 2: x2, 3: Fraction(1)}
    groups = [(3 * g, 3 * g + 1, 3 * g + 2) for g in range(d)]
    n = 3 * d
    # enumerate the support of P_d and group it into block triples
    blocks = {}
    for A in itertools.combinations(range(n), d):
        rest = [e for e in range(n) if e not in A]
        for B in itertools.combinations(rest, d):
            C = tuple(e for e in rest if e not in B)
            key = tuple((sum(e in A for e in g), sum(e in B for e in g), sum(e in C for e in g)) for g in groups)
            blocks.setdefault(key, []).append((A, B, C))
    # per-group subtensor check: the support of block s is the product of the local supports, local sizes as claimed
    for key, trips in blocks.items():
        prod = 1
        for gi, g in enumerate(groups):
            loc = set((tuple(e in A for e in g), tuple(e in B for e in g)) for (A, B, C) in trips)
            t = key[gi]
            nz = sorted(v for v in t if v)
            want = {(3,): 1, (1, 2): 3, (1, 1, 1): 6}[tuple(nz)]
            assert len(loc) == want
            if nz == [1, 2]:      # wire: the two nonzero legs determine each other (bijection), third leg trivial
                legs = [i for i in range(3) if t[i]]
                proj = lambda trip, i: tuple(e in trip[i] for e in g)
                pairs = set((proj(tr, legs[0]), proj(tr, legs[1])) for tr in trips)
                assert len(set(p[0] for p in pairs)) == 3 and len(set(p[1] for p in pairs)) == 3 and len(pairs) == 3
            prod *= want
        assert prod == len(trips)
    # distribution
    W = {key: math.prod(x[t[0]] * x[t[1]] * x[t[2]] for t in key) for key in blocks}
    Z = sum(W.values())
    P = {key: w / Z for key, w in W.items()}
    margs = []
    for ax in range(3):
        Q = {}
        for key, p in P.items():
            I = tuple(t[ax] for t in key)
            Q[I] = Q.get(I, 0) + p
        margs.append(Q)
    assert margs[0] == margs[1] == margs[2]
    Q = margs[0]
    E210 = sum(p * sum(1 for t in key if sorted(t) == [0, 1, 2]) for key, p in P.items())
    E111 = sum(p * sum(1 for t in key if t == (1, 1, 1)) for key, p in P.items())
    Hlo = Fraction(0)
    for q in Q.values():
        lo, hi = log2_enclosure(1 / q)
        Hlo += q * lo
    l3lo, _ = log2_enclosure(Fraction(3))
    LB = Hlo + E210 * Fraction(3, 4) * l3lo + E111 * (l3lo + Fraction(1, 12))
    _, ltar_hi = log2_enclosure(target)
    def down(fr, digits):        # decimal display rounded down (integer arithmetic): a valid lower bound
        v = fr.numerator * 10 ** digits // fr.denominator
        return f"{v // 10 ** digits}.{v % 10 ** digits:0{digits}d}"

    def up(fr, digits):          # decimal display rounded up: a valid upper bound
        v = -((-fr.numerator * 10 ** digits) // fr.denominator)
        return f"{v // 10 ** digits}.{v % 10 ** digits:0{digits}d}"

    print(f"CHECK A two-level d={d} x1={x1} x2={x2}: blocks={len(blocks)}, structure OK, marginals equal;"
          f" E210={E210} E111={E111}; certified log2 V >= {down(LB, 9)} (rounded down);"
          f" log2({target}) <= {up(ltar_hi, 9)} (rounded up); V > {target}: {LB > ltar_hi}", flush=True)
    assert LB > ltar_hi


if __name__ == "__main__":
    main()
