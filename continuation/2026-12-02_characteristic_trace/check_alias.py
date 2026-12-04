"""Exact finite test of frequency collisions; no test of the analytic kernel."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm


@lru_cache(None)
def mu(n):
    return 1 if n == 1 else -sum(mu(d) for d in range(1, n) if n % d == 0)


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def ramanujan(r, n):
    return sum(e * mu(r // e) for e in range(1, r + 1)
               if r % e == 0 and n % e == 0)


def main():
    # Sharp arithmetic test weight 1_{a<=9}; only odd a can contribute.
    cutoff = 9
    ds = [r for r in range(1, cutoff + 1, 2) if mu(r)]
    period = 4 * lcm(*ds)
    b0 = [chi(n) * sum(mu(a) for a in ds if n % a == 0)
          for n in range(period)]
    print(f"period={period}; odd squarefree divisors={ds}")
    expected = {
        "signed": (Fraction(34, 105), 0, Fraction(61, 15), Fraction(2)),
        "erased": (Fraction(176, 105), 210, Fraction(1089, 35), Fraction(494, 105)),
        "no_coprime": (Fraction(34, 105), 210, Fraction(1372, 405), Fraction(16, 9)),
    }
    for mode, want in expected.items():
        U = {r: sum((Fraction(abs(mu(m)) if mode == "erased" else mu(m), m)
                     for m in range(1, cutoff // r + 1, 2)
                     if gcd(r, m) == 1 or mode == "no_coprime"), Fraction())
             for r in ds}
        blocks = [[Fraction(chi(n) * mu(r) * ramanujan(r, n), r) * U[r]
                   for n in range(period)] for r in ds]
        seq = [sum(v) for v in zip(*blocks)]

        def samples(s):
            return [s[h] + 2 * s[(h + 1) % period] + 3 * s[(h + 4) % period]
                    for h in range(period)]

        def ms(s):
            return sum(z*z for z in s) / period

        v = samples(seq)
        cur = U[1], sum(a != b for a, b in zip(b0, seq)), ms(v), v[0]
        assert cur == want, (mode, cur, want)
        assert ms(v) == sum(ms(samples(a)) for a in blocks), mode
        print(f"{mode}: U1={cur[0]}, discrepancies={cur[1]}, "
              f"mean_square={cur[2]}, phase_zero={cur[3]}; orthogonality=exact")
    print("PASS: inversion, two refuted controls, and grouped Parseval.")


if __name__ == "__main__":
    main()
