"""CHECK A (exact integer / Fraction arithmetic only). Theorem 1 ingredients for P_d, d = 1..DMAX, pair blocking.

Pairs pi_j = {2j, 2j+1} (j < m = floor(3d/2)), remaining elements singletons. Verifies, for every d and every m in 0..floor(3d/2):
 (1) the support of P_d splits into block triples s; each block subtensor is the matrix multiplication tensor
     <2^r, 2^p, 2^q> (p = #xy-mixed pairs, q = #yz, r = #zx): checked by an explicit bijection of supports;
 (2) tight block labels alpha(I)+beta(J)+gamma(K) = 0 with injective alpha, beta, gamma;
 (3) P(s) = vol(s)/|supp| satisfies log2 P(s) + log2|supp| = mixed(s) = (n1(I)+n1(J)+n1(K))/2  (exponential family);
 (4) the three block marginals are Q(I) = |X_I|/N (exact Fractions), so H(P_i) = log2 N - E_Q[n1] for i = 1,2,3;
 (5) E_P[mixed] = (3/2) E_Q[n1] and E_Q[n1] = m * 4d / (3(3d-1)) exactly;
 (6) the bound log2 N + (omega/2 - 1) E_Q[n1] at omega = 9/4, i.e. N * 2^(E n1 / 8), bracketed by integers via exact
     power comparisons; and the upper limit N^(9/8) bracketed the same way.
"""
import itertools
import math
import sys
from fractions import Fraction


def analyse(d, m):
    n = 3 * d
    pairs = [(2 * j, 2 * j + 1) for j in range(m)]
    singles = list(range(2 * m, n))
    groups = [list(p) for p in pairs] + [[e] for e in singles]
    subsets = [frozenset(c) for c in itertools.combinations(range(n), d)]
    N = len(subsets)

    def block(A):
        return tuple(len(A & set(g)) for g in groups)

    def n1(I):
        return sum(1 for j in range(m) if I[j] == 1)

    # support of P_d: ordered partitions (A,B,C)
    supp = []
    for A in subsets:
        rest = [e for e in range(n) if e not in A]
        for Bt in itertools.combinations(rest, d):
            B = frozenset(Bt)
            C = frozenset(e for e in rest if e not in B)
            supp.append((A, B, C))
    assert len(supp) == N * math.comb(2 * d, d)
    # (1) block triples and their subtensors
    bt = {}
    for (A, B, C) in supp:
        bt.setdefault((block(A), block(B), block(C)), []).append((A, B, C))
    xsize = {}
    for A in subsets:
        xsize[block(A)] = xsize.get(block(A), 0) + 1
    for (I, J, K), trip in bt.items():
        for g in range(len(groups)):
            assert I[g] + J[g] + K[g] == len(groups[g])
        xy = [j for j in range(m) if I[j] == 1 and J[j] == 1]
        yz = [j for j in range(m) if J[j] == 1 and K[j] == 1]
        zx = [j for j in range(m) if K[j] == 1 and I[j] == 1]
        p, q, r = len(xy), len(yz), len(zx)
        # explicit coordinates: i = choice in zx pairs (which element goes to A), j = choice in xy pairs, k = choice in yz pairs
        def ch(S, js):
            return tuple(pairs[t][0] in S for t in js)
        xmap, ymap, zmap = {}, {}, {}
        seen = set()
        for (A, B, C) in trip:
            i, j, k = ch(A, zx), ch(A, xy), ch(B, yz)
            for mp, key, val in ((xmap, A, (i, j)), (ymap, B, (j, k)), (zmap, C, (k, i))):
                assert mp.setdefault(key, val) == val
            seen.add((i, j, k))
        # bijections onto {0,1}^r x {0,1}^p etc. and support = all (i,j,k)
        assert len(set(xmap.values())) == len(xmap) == 2 ** (r + p)
        assert len(set(ymap.values())) == len(ymap) == 2 ** (p + q)
        assert len(set(zmap.values())) == len(zmap) == 2 ** (q + r)
        assert len(seen) == len(trip) == 2 ** (p + q + r)
        # every x-variable of block I occurs (block X_I is exactly the set of A with block(A)=I)
        assert len(xmap) == xsize[I]
        # (3) exponential family: mixed = (n1(I)+n1(J)+n1(K))/2
        assert 2 * (p + q + r) == n1(I) + n1(J) + n1(K)
    # (2) tight labels: alpha(I) = sum I_g 3^g, beta same, gamma(K) = sum (K_g - |g|) 3^g
    xb = set(I for (I, _, _) in bt)
    alpha = {I: sum(I[g] * 3 ** g for g in range(len(groups))) for I in xb}
    gamma = {K: sum((K[g] - len(groups[g])) * 3 ** g for g in range(len(groups))) for K in xb}
    assert len(set(alpha.values())) == len(alpha) and len(set(gamma.values())) == len(gamma)
    for (I, J, K) in bt:
        assert alpha[I] + alpha[J] + gamma[K] == 0
    # (4) marginals
    S = len(supp)
    P = {s: Fraction(len(t), S) for s, t in bt.items()}
    for axis in range(3):
        Q = {}
        for s, v in P.items():
            Q[s[axis]] = Q.get(s[axis], 0) + v
        for I, v in Q.items():
            assert v == Fraction(xsize[I], N), (axis, I)
    En1 = sum(Fraction(xsize[I], N) * n1(I) for I in xsize)
    Emixed = sum(v * sum(1 for j in range(m) if [s[0][j], s[1][j], s[2][j]].count(1) == 2) for s, v in P.items())
    assert Emixed == Fraction(3, 2) * En1
    closed = Fraction(m * 4 * d, 3 * (3 * d - 1))
    assert En1 == closed, (En1, closed)
    return N, En1, len(bt)


def bracket_root(base_num, base_den, mult, e_num, e_den):
    """value v = mult * 2^(e_num/e_den) * (base_num/base_den) ; return integers lo < v < lo+1 by exact comparison of
    v^e_den = mult^e_den * 2^e_num * ..."""
    # v = mult * 2^(e) with e = e_num/e_den; v^e_den = mult^e_den * 2^e_num
    target = Fraction(mult) ** e_den * Fraction(2) ** e_num
    lo = 0
    while Fraction(lo + 1) ** e_den <= target:
        lo += 1
    assert Fraction(lo) ** e_den < target < Fraction(lo + 1) ** e_den
    return lo


def main():
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for d in range(1, dmax + 1):
        for m in range(0, 3 * d // 2 + 1):
            N, En1, nb = analyse(d, m)
            print(f"d={d} m={m}: N={N}, block triples={nb}, E[n1]={En1} (closed form OK); all structural checks passed",
                  flush=True)
        m = 3 * d // 2
        En1 = Fraction(m * 4 * d, 3 * (3 * d - 1))
        e = En1 / 8                       # exponent of 2 at omega = 9/4: (omega/2 - 1) = 1/8
        lo = bracket_root(1, 1, N, e.numerator, e.denominator)
        # limit N^(9/8): bracket by (lo2)^8 < N^9 < (lo2+1)^8
        lo2 = 0
        while (lo2 + 1) ** 8 <= N ** 9:
            lo2 += 1
        print(f"RESULT d={d}: AR(P_d) >= N*2^({e}) with N={N}; {lo} < N*2^({e}) < {lo + 1}; "
              f"upper limit of the method N^(9/8): {lo2} < N^(9/8) < {lo2 + 1}", flush=True)


if __name__ == "__main__":
    main()
