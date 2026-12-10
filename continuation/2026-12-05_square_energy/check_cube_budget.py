"""Exact integer certificate for the middle range of the Q3 cube estimate."""
from fractions import Fraction


def upper_inverse_cuberoot(k, scale=10**6):
    lo, hi = 0, scale
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if k * mid**3 >= scale**3:
            hi = mid
        else:
            lo = mid
    assert k * hi**3 >= scale**3
    return Fraction(hi, scale)


def upper_log_budget(k):
    eta = upper_inverse_cuberoot(k)
    loss = max(Fraction(), 3 * eta / 5 - Fraction(1, 10))
    # ln(n) < bit_length(n) for positive integers.
    return (loss * (k + 1)**3 + 20 + 6 * k.bit_length()
            + 2 * k * (32*k).bit_length())


if __name__ == "__main__":
    bounds = [(upper_log_budget(k), k) for k in range(32, 256)]
    maximum, k = max(bounds)
    assert maximum < 48999
    assert 256 * 4**3 > 25**3
    assert all(upper_log_budget(k) < 48999 for k in range(32, 256))
    print("intervals:", len(bounds), "maximum rational upper bound:", maximum,
          "at k =", k)
