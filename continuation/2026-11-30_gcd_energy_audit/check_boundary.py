#!/usr/bin/env python3
"""Exact finite controls only. Prediction: both routes agree; each listed mutation is detected."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
import json


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def multiply(a, b, order):
    return [sum((a[k] * b[n-k] for k in range(n+1)), F()) for n in range(order+1)]


def series_jet(h, m, j):
    """Taylor coefficient at v=1, directly from the log and binomial series."""
    log = [F()] + [F((-1)**k, k) for k in range(1, m+1)]  # -log(1+t)
    power = [F(1)] + [F()] * m
    var = [F()] * (m+1)
    for k in range(m+1):
        for i in range(m+1):
            var[i] += h[j+k] * power[i] / factorial(k)
        power = multiply(power, log, m)
    weight = [F(1)]
    for k in range(1, m+1):
        weight.append(weight[-1] * F(1-2*k, 2*k))  # (1+t)^(-1/2)
    return factorial(m) * multiply(var, weight, m)[m]


def test_jets():
    total = wrong = 0
    for seed in range(1, 8):
        h = [F((-1)**(n+seed) * (n*n-seed), seed+n+1) for n in range(18)]
        @lru_cache(maxsize=None)
        def jet(m, j, omit_half=False):
            if not m:
                return h[j]
            return ((m-1) + (0 if omit_half else F(1, 2))) * jet(m-1, j, omit_half) + jet(m-1, j+1, omit_half)
        for m in range(12):
            for j in range(5):
                oracle = series_jet(h, m, j)
                require((-1)**m * jet(m, j) == oracle, ("log jet", seed, m, j))
                wrong += ((-1)**m * jet(m, j, True) != oracle)
                total += 1
    require(wrong > total//2, "missing half shift not detected")
    return {"series_vs_jet": total, "missing_half_shift_mismatches": wrong}


def mu(n):
    ans = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            ans = -ans
            if n % p == 0:
                return 0
        p += 1
    return -ans if n > 1 else ans


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def test_boundary():
    """Two finite representations in the Dirichlet-convolution algebra, with fractional cuts."""
    N = 384
    K = [F()] + [F((k*k+3*k+1) % 17-6, 1+k % 4) if k <= 31 else F() for k in range(1, N+1)]
    H = [F()] * (N+1)
    for q in range(1, N+1):
        for r in range(1, min(N//q, 31)+1):
            H[q*r] += chi(q)*K[r]
    fail_sign = fail_transition = total = 0
    for D in (2, 5, 10, 17, 31):
        def high(a):
            return min(F(1), max(F(), F(a-D, D)))
        direct = [F()] * (N+1)
        wrong = [F()] * (N+1)
        for a in range(1, N+1):
            w = mu(a)*chi(a)
            if w:
                for r in range(1, N//a+1):
                    direct[a*r] += w*high(a)*H[r]
                    wrong[a*r] += w*(a > D)*H[r]
        for n in range(1, N+1):
            cut = sum((mu(a)*chi(a)*(1-high(a))*H[n//a] for a in range(1, min(2*D, n)+1)
                       if n % a == 0), F())
            require(direct[n] == K[n]-cut, ("boundary identity", D, n))
            fail_sign += direct[n] != K[n]+cut
            fail_transition += direct[n] != wrong[n]
            total += 1
    require(fail_sign > 0 and fail_transition > 0, "boundary mutations were not detected")
    return {"direct_vs_short": total, "short_sign_mismatches": fail_sign,
            "lost_transition_mismatches": fail_transition}


def cprod(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def test_moments():
    """At b=1/4 substitute y=4*t^4; int t^m exp(-(1-i)t) is m!/(1-i)^(m+1)."""
    powers = [(F(1), F())]
    for _ in range(100):
        powers.append(cprod(powers[-1], (F(1, 2), F(1, 2))))
    wrong = 0
    for n in range(21):
        scale = 16 * 4**n * factorial(4*n+3)
        re, im = powers[4*n+4]
        require(scale*im == 0, ("integer moment", n))
        wrong += (scale*re != 0)  # cosine instead of sine
    require(wrong == 21, "cosine mutation failed")
    fractional = 8 * powers[2][1]  # int y^(-1/2) f(y)dy, not an integer moment
    require(fractional == 4, "noninteger Mellin input confused with a zero moment")
    return {"integer_moments": 21, "cosine_mismatches": wrong,
            "scale_mellin_r_half_divided_by_beta": str(fractional)}


def main():
    print(json.dumps({"status": "PASSED", "arithmetic": test_boundary(), "jet": test_jets(),
                      "moments": test_moments()}, sort_keys=True))


if __name__ == "__main__":
    main()
