"""Exact rational certificates for elementary constants in Jordan_bounds_RU.md."""
from fractions import Fraction as F


def exp_bounds(x, n=120):
    """Taylor lower and upper bounds for exp(x), 0 <= x < n+2."""
    assert 0 <= x < n + 2
    term = F(1)
    total = term
    for k in range(1, n + 1):
        term = term * x / k
        total += term
    rest = term * x / (n + 1) / (1 - x / (n + 2))
    return total, total + rest


def inv_exp_upper(x):
    return 1 / exp_bounds(F(x))[0]


# Rational enclosures for pi from Machin's identity and alternating atan series.
def atan_bounds(x, n=30):
    assert n % 2 == 0
    partial = sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(n))
    return partial, partial + x**(2*n + 1) / (2*n + 1)


al, au = atan_bounds(F(1, 5))
bl, bu = atan_bounds(F(1, 239))
pi_lo, pi_hi = 16*al - 4*bu, 16*au - 4*bl
zeta3_hi = sum(F(1, n**3) for n in range(1, 31)) + F(1, 2*30**2)
root_pi_hi = F(1254, 1000)
assert root_pi_hi**2 > pi_hi/2
c1_hi = root_pi_hi*(2/pi_lo)**3*zeta3_hi*(216*inv_exp_upper(3) + 48*inv_exp_upper(2))
assert c1_hi < 7
assert 8*(2*pi_hi+7) < 107
assert pi_lo**2/16 > F(1, 2)

# Remainder control of the divisor estimate in the upper denominator tail.
s = sum((j+1)**5 * inv_exp_upper(F(j*j, 2)) for j in range(6))
ratio = F(8, 7)**5 * inv_exp_upper(F(13, 2))
assert ratio < F(1, 2)
assert s + 2*(7**5)*inv_exp_upper(18) < 100

# Single opposite pair counterexample. Terms h>=3 bounded by a geometric tail.
assert F(4, 3)**3*inv_exp_upper(56) < F(1, 2)
tail = 2*64*27*inv_exp_upper(72)
assert tail < F(1, 10**26)
assert 52/exp_bounds(F(81, 10))[1] - tail > F(1, 100)
assert 301*inv_exp_upper(F(200, 9)) + tail < F(1, 10**6)
assert F(1, 26*10**6) - F(1, 12400) < -F(1, 13000)
assert pi_lo/(32160*26000) > F(1, 10**9)
print('Jordan compact bound, two tail bounds, and fixed-pair constants: PASS')
