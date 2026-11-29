"""CHECK C, two-level bound of Theorem 2 (written independently of check_A_twolevel.py and check_B_twolevel.py).

Integer arithmetic only. No floating point, no decimal module, no series.

Block triples of P_d for the grouping of [3d] into d triples are sequences s = (t_1, ..., t_d) of local types
t = (a, b, c), a + b + c = 3, with sum_g a_g = sum_g b_g = d. The weight of s is prod_g x[a_g] x[b_g] x[c_g]
(x[0] = x[3] = 1). P(s) = weight / Z (exact Fractions). Q = x-marginal.

Lower bound of Theorem 2 (premise omega_F >= omega, omega a rational >= 2 given on the command line):
    F(omega) = H(Q) + (omega/3) log2(3) E[n210] + E[n111] (log2(3) + (omega - 2)/3).

Logarithms are enclosed by the bit-by-bit squaring method on integer mantissas with directed rounding:
for y in [1, 2), log2 y = sum_j b_j 2^-j, where b_j = 1 iff y_j^2 >= 2 (y_{j+1} = y_j^2 / 2^{b_j}).
Lower and upper mantissas are rounded down and up respectively, so every decided bit is correct; the procedure stops
at the first undecidable bit. The result is a rational interval [lo, hi] that contains log2 r.

Usage: check_C_twolevel_integer.py d x1 x2 omega target [bracket_lo bracket_hi]
  Prints certified rational enclosures of F(omega), checks F(omega) > log2(target), and, if given, checks
  bracket_lo < 2^F(omega) < bracket_hi.
"""
import itertools
import math
import sys
from fractions import Fraction

PREC = 512      # mantissa bits
STEPS = 96      # bits of log2 to determine


def log2_interval(r):
    r = Fraction(r)
    assert r > 0
    e = r.numerator.bit_length() - r.denominator.bit_length()
    # adjust e so that 2^e <= r < 2^(e+1), by exact comparisons
    while Fraction(2) ** e > r:
        e -= 1
    while Fraction(2) ** (e + 1) <= r:
        e += 1
    y = r / Fraction(2) ** e
    assert 1 <= y < 2
    one = 1 << PREC
    two = 2 << PREC
    lo = (y.numerator << PREC) // y.denominator                    # floor(y 2^PREC)
    hi = -((-(y.numerator << PREC)) // y.denominator)              # ceil(y 2^PREC)
    assert one <= lo <= hi
    acc = Fraction(0)
    width = Fraction(1)
    for j in range(1, STEPS + 1):
        lo = (lo * lo) >> PREC
        hi = -((-(hi * hi)) >> PREC)
        if lo >= two:
            bit = 1
            lo = lo >> 1
            hi = -((-hi) >> 1)
        elif hi < two:
            bit = 0
        else:
            break                       # bit j undecidable at this precision: keep the enclosure so far
        acc += Fraction(bit, 2 ** j)
        width = Fraction(1, 2 ** j)
        assert one <= lo
    return e + acc, e + acc + width


def local_types():
    return [(a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]


def main():
    d = int(sys.argv[1])
    x1, x2, omega, target = (Fraction(v) for v in sys.argv[2:6])
    bracket = (Fraction(sys.argv[6]), Fraction(sys.argv[7])) if len(sys.argv) > 7 else None
    assert omega >= 2
    x = {0: Fraction(1), 1: x1, 2: x2, 3: Fraction(1)}
    blocks = [s for s in itertools.product(local_types(), repeat=d)
              if sum(t[0] for t in s) == d and sum(t[1] for t in s) == d]
    # support size of every block = product of multinomials 3!/(a!b!c!); total must be |supp P_d| = C(3d,d) C(2d,d)
    supp = sum(math.prod(math.factorial(3) // (math.factorial(t[0]) * math.factorial(t[1]) * math.factorial(t[2]))
                         for t in s) for s in blocks)
    assert supp == math.comb(3 * d, d) * math.comb(2 * d, d)
    w = {s: math.prod(x[t[0]] * x[t[1]] * x[t[2]] for t in s) for s in blocks}
    Z = sum(w.values())
    P = {s: v / Z for s, v in w.items()}
    assert sum(P.values()) == 1
    margs = []
    for ax in range(3):
        m = {}
        for s, p in P.items():
            key = tuple(t[ax] for t in s)
            m[key] = m.get(key, Fraction(0)) + p
        margs.append(m)
    assert margs[0] == margs[1] == margs[2]
    Q = margs[0]
    e210 = sum(p * sum(1 for t in s if sorted(t) == [0, 1, 2]) for s, p in P.items())
    e111 = sum(p * sum(1 for t in s if t == (1, 1, 1)) for s, p in P.items())
    H_lo = H_hi = Fraction(0)
    for q in Q.values():
        lo, hi = log2_interval(1 / q)
        H_lo += q * lo
        H_hi += q * hi
    l3_lo, l3_hi = log2_interval(3)
    c210 = omega / 3 * e210
    F_lo = H_lo + c210 * l3_lo + e111 * (l3_lo + (omega - 2) / 3)
    F_hi = H_hi + c210 * l3_hi + e111 * (l3_hi + (omega - 2) / 3)
    t_lo, t_hi = log2_interval(target)
    ok = F_lo > t_hi
    def num(fr):                    # decimal display of floor(fr * 10^12) / 10^12, integer arithmetic only
        v = fr.numerator * 10 ** 12 // fr.denominator
        return f"{v // 10 ** 12}.{v % 10 ** 12:012d}"
    print(f"CHECK C d={d} x1={x1} x2={x2} omega={omega}: block triples={len(blocks)}, support={supp} "
          f"(= C(3d,d)C(2d,d)), marginals equal; E[n210]={e210}, E[n111]={e111}", flush=True)
    print(f"  certified enclosure: {num(F_lo)} <= F(omega) <= {num(F_hi)} (width < 2^-"
          f"{(F_hi - F_lo).denominator.bit_length() - (F_hi - F_lo).numerator.bit_length() - 1}); "
          f"log2({target}) <= {num(t_hi)}; F(omega) > log2({target}): {ok}", flush=True)
    assert ok
    if bracket is not None:
        b_lo_hi = log2_interval(bracket[0])[1]
        b_hi_lo = log2_interval(bracket[1])[0]
        okb = b_lo_hi < F_lo and F_hi < b_hi_lo
        print(f"  bracket: {bracket[0]} < 2^F(omega) < {bracket[1]}: {okb}", flush=True)
        assert okb


if __name__ == "__main__":
    main()
