"""CHECK B (independent of check A: own encoding, own algorithms; exact integers / Fractions only).

P_d is encoded by colourings c in {0,1,2}^(3d) with each colour used d times (c[e] = which of A,B,C holds e).
Pairs (2j, 2j+1), j < m = floor(3d/2). The x-block of a colouring is the vector of x-counts per group, read off c.
Verifies:
 (a) every block subtensor is, as a 0/1 array, the Kronecker product over groups of the per-group pieces, and each
     per-pair piece is a single entry (pure pair) or a 2-dimensional wire (identity matrix in two legs);
 (b) exponential-family property: solves EXACTLY (Gaussian elimination over Q) for functions fX, fY, fZ on blocks
     with fX(I)+fY(J)+fZ(K) = log2 vol(s) for all block triples s (no use of any closed formula);
 (c) the laser quantity V = 2^(min_i H(P_i) + (3/4) E_P[log2 vol]) is computed EXACTLY as an algebraic number:
     V^D = prod_I (1/Q(I))^(D Q(I)) * 2^((3/4) D E)   with D a common denominator, then compared with integers
     and with N * 2^(E[n1]/8) by exact big-integer identities.
"""
import itertools
import math
import sys
from fractions import Fraction


def colourings(d):
    n = 3 * d
    for A in itertools.combinations(range(n), d):
        rest = [e for e in range(n) if e not in A]
        for B in itertools.combinations(rest, d):
            c = [2] * n
            for e in A:
                c[e] = 0
            for e in B:
                c[e] = 1
            yield tuple(c)


def solve_exact(rows, rhs, nvar):
    """Gaussian elimination over Q; returns True iff the system is consistent."""
    M = [dict(r) for r in rows]
    b = list(rhs)
    piv_rows = []
    pivcol = {}
    for i in range(len(M)):
        row, val = M[i], b[i]
        # reduce by existing pivots
        changed = True
        while changed:
            changed = False
            for col in list(row.keys()):
                if col in pivcol:
                    pr, pv = piv_rows[pivcol[col]]
                    f = row[col]
                    for cc, vv in pr.items():
                        nv = row.get(cc, 0) - f * vv
                        if nv == 0:
                            row.pop(cc, None)
                        else:
                            row[cc] = nv
                    val -= f * pv
                    changed = True
                    break
        if not row:
            if val != 0:
                return False
            continue
        col = min(row)
        f = row[col]
        row = {cc: Fraction(vv) / f for cc, vv in row.items()}
        val = Fraction(val) / f
        pivcol[col] = len(piv_rows)
        piv_rows.append((row, val))
    return True


def main():
    d = int(sys.argv[1])
    n = 3 * d
    m = n // 2
    groups = [(2 * j, 2 * j + 1) for j in range(m)] + [(e,) for e in range(2 * m, n)]
    N = math.comb(n, d)
    per_block = {}
    for c in colourings(d):
        key = tuple(tuple(sum(1 for e in g if c[e] == col) for g in groups) for col in range(3))
        per_block.setdefault(key, []).append(c)
    total = sum(len(v) for v in per_block.values())
    assert total == N * math.comb(2 * d, d)
    # (a) Kronecker structure of every block subtensor
    for key, cs in per_block.items():
        vol = 1
        for gi, g in enumerate(groups):
            cnt = (key[0][gi], key[1][gi], key[2][gi])
            if len(g) == 2 and sorted(cnt) == [0, 1, 1]:
                vol *= 2
        assert len(cs) == vol
        # the set of colourings must be the product over groups of the allowed local colourings
        local = []
        for gi, g in enumerate(groups):
            loc = set(tuple(c[e] for e in g) for c in cs)
            local.append(loc)
            if len(g) == 2:
                cnt = (key[0][gi], key[1][gi], key[2][gi])
                assert len(loc) == (2 if sorted(cnt) == [0, 1, 1] else 1)
                if len(loc) == 2:     # wire: the two local colourings are swaps of each other (identity matrix)
                    a, b = sorted(loc)
                    assert a == (b[1], b[0]) and a[0] != a[1]
        prod = 1
        for loc in local:
            prod *= len(loc)
        assert prod == len(cs)
        assert set(tuple(itertools.chain.from_iterable(t)) for t in itertools.product(*local)) == \
            set(tuple(c[e] for g in groups for e in g) for c in cs)
    # (b) exponential family, exact linear algebra
    xb = sorted(set(k[0] for k in per_block) | set(k[1] for k in per_block) | set(k[2] for k in per_block))
    idx = {b: i for i, b in enumerate(xb)}
    nb = len(xb)
    rows, rhs = [], []
    for key, cs in per_block.items():
        lv = Fraction(len(cs).bit_length() - 1)     # log2 vol, vol is a power of 2
        assert 2 ** int(lv) == len(cs)
        rows.append({idx[key[0]]: 1, nb + idx[key[1]]: 1, 2 * nb + idx[key[2]]: 1})
        rhs.append(lv)
    assert solve_exact(rows, rhs, 3 * nb), "log vol is not a sum of marginal functions"
    # (c) exact value of the laser quantity
    P = {k: Fraction(len(v), total) for k, v in per_block.items()}
    E = sum(p * (len(per_block[k]).bit_length() - 1) for k, p in P.items())     # E_P[log2 vol]
    margs = []
    for ax in range(3):
        Q = {}
        for k, p in P.items():
            Q[k[ax]] = Q.get(k[ax], 0) + p
        margs.append(Q)
    # entropies of the three marginals compared exactly: 2^(D H) = prod (1/q)^(D q)
    D = 1
    for Q in margs:
        for q in Q.values():
            D = D * q.denominator // math.gcd(D, q.denominator)
    e34 = Fraction(3, 4) * E
    D2 = D * e34.denominator
    def pow2H(Q, L):   # returns exact rational 2^(L*H(Q)) for L a multiple of all denominators
        v = Fraction(1)
        for q in Q.values():
            ex = L * q
            assert ex.denominator == 1
            v *= (1 / q) ** int(ex)
        return v
    vals = [pow2H(Q, D2) for Q in margs]
    assert vals[0] == vals[1] == vals[2]            # equal marginal entropies (so min = each)
    VD = vals[0] * Fraction(2) ** int(D2 * e34)     # V^(D2)
    # compare with N * 2^(E[n1]/8), E[n1] = (2/3) E_P[log2 vol]
    En1 = Fraction(2, 3) * E
    ex = D2 * En1 / 8
    assert ex.denominator == 1
    assert VD == Fraction(N) ** D2 * Fraction(2) ** int(ex), "V != N 2^(E n1 / 8)"
    lo = 0
    while Fraction(lo + 1) ** D2 <= VD:
        lo += 1
    print(f"CHECK B d={d} m={m}: blocks={len(per_block)}, Kronecker/wire structure OK, exponential family OK (exact),"
          f" marginal entropies equal, V = N*2^({En1/8}) exactly, {lo} < V < {lo+1}; V > N: {VD > Fraction(N) ** D2}",
          flush=True)


if __name__ == "__main__":
    main()
