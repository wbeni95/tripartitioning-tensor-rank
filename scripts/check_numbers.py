"""Exact checks of every decimal constant stated in the paper outside Theorem 2 (integers and Fractions only).

Each claim of the form  c * 2^(p/q) > v  (or < v) is checked as an exact comparison of q-th powers.
Also checks mu_d = floor(3d/2) * 4d / (3(3d-1)) against the probability formula for d <= 300, and mu_d / 8 for d <= 4.
"""
import math
from fractions import Fraction


def check(label, ok):
    print(f"{'OK ' if ok else 'FAIL'} {label}", flush=True)
    assert ok


def main():
    # Theorem 1 at omega = 9/4: AR(P_d) >= C(3d,d) * 2^(mu_d / 8)
    for d in range(1, 301):
        m = 3 * d // 2
        N = math.comb(3 * d, d)
        prob = Fraction(2 * math.comb(3 * d - 2, d - 1), N)
        assert prob == Fraction(4 * d, 3 * (3 * d - 1)), d
        mu = m * prob
        assert mu == Fraction(m * 4 * d, 3 * (3 * d - 1))
    check("Pr[|A cap g| = 1] = 2 C(3d-2,d-1)/C(3d,d) = 4d/(3(3d-1)) for 1 <= d <= 300", True)
    mus = {d: Fraction((3 * d // 2) * 4 * d, 3 * (3 * d - 1)) for d in range(1, 5)}
    check(f"mu_d / 8 for d = 1..4: {[str(mus[d] / 8) for d in range(1, 5)]} == ['1/12', '1/5', '1/4', '4/11']",
          [mus[d] / 8 for d in range(1, 5)] == [Fraction(1, 12), Fraction(1, 5), Fraction(1, 4), Fraction(4, 11)])
    # c * 2^(1/q) > v  <=>  2 * c^q > v^q  (all positive)
    check("3 * 2^(1/12) > 3.17      [2 * 300^12 > 317^12]", 2 * 300 ** 12 > 317 ** 12)
    check("3 * 2^(1/12) < 3.18      [2 * 300^12 < 318^12]", 2 * 300 ** 12 < 318 ** 12)
    check("15 * 2^(1/5) > 17.2      [2 * 150^5 > 172^5]", 2 * 150 ** 5 > 172 ** 5)
    check("15 * 2^(1/5) < 17.3      [2 * 150^5 < 173^5]", 2 * 150 ** 5 < 173 ** 5)
    check("84 * 2^(1/4) > 99.8      [2 * 840^4 > 998^4]", 2 * 840 ** 4 > 998 ** 4)
    check("84 * 2^(1/4) < 99.9      [2 * 840^4 < 999^4]", 2 * 840 ** 4 < 999 ** 4)
    check("495 * 2^(4/11) > 636     [2^4 * 495^11 > 636^11]", 2 ** 4 * 495 ** 11 > 636 ** 11)
    check("(27/4) * 2^(1/12) > 7.15 [2 * 675^12 > 715^12]", 2 * 675 ** 12 > 715 ** 12)
    check("(27/4) * 2^(1/12) < 7.16 [2 * 675^12 < 716^12]", 2 * 675 ** 12 < 716 ** 12)
    # C(3d,d)^(1/d) -> 27/4: ratio of consecutive terms
    for d in range(1, 50):
        r = Fraction(math.comb(3 * d + 3, d + 1), math.comb(3 * d, d))
        assert r == Fraction((3 * d + 1) * (3 * d + 2) * (3 * d + 3), (d + 1) * (2 * d + 1) * (2 * d + 2))
    check("C(3d+3,d+1)/C(3d,d) = (3d+1)(3d+2)(3d+3)/((d+1)(2d+1)(2d+2)) for d < 50 (limit 27/4)", True)
    # Theorem 3 caps N^(9/8)
    check("3^(9/8) < 3.45            [3^9 * 100^8 < 345^8]", 3 ** 9 * 100 ** 8 < 345 ** 8)
    check("21 < 15^(9/8) < 22         [21^8 < 15^9 < 22^8]", 21 ** 8 < 15 ** 9 < 22 ** 8)
    check("146 < 84^(9/8) < 147       [146^8 < 84^9 < 147^8]", 146 ** 8 < 84 ** 9 < 147 ** 8)
    check("146.1 < 84^(9/8) < 146.2   [1461^8 < 84^9 * 10^8 < 1462^8]", (1461 ** 8) < 84 ** 9 * 10 ** 8 < 1462 ** 8)
    # comparisons with the border-rank bounds quoted in the paper
    check("84^(9/8) < 150 and 15^(9/8) < 26", 84 ** 9 < 150 ** 8 and 15 ** 9 < 26 ** 8)
    # scope of the cap: N^(omega/2) stays below 150 (resp. 26) for omega <= 2.26, but not for omega = 2.27 < 2.3713
    check("omega = 2.26: 84^1.13 < 150 and 15^1.13 < 26   [84^113 < 150^100, 15^113 < 26^100]",
          84 ** 113 < 150 ** 100 and 15 ** 113 < 26 ** 100)
    check("omega = 2.27: 84^1.135 > 150                   [84^227 > 150^200]", 84 ** 227 > 150 ** 200)
    print("ALL OK", flush=True)


if __name__ == "__main__":
    main()
