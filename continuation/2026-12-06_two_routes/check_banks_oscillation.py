"""Interval certificate for the signed Banks sum. Python 3 and mpmath 1.3."""
from itertools import product
from math import comb
from mpmath import iv

iv.dps = 42
# Each interval has upper endpoint equal to the decimal below plus 10^(-17).
root_lows = ["6.02094890469759665", "10.24377030416655455",
             "12.98809801231242250", "16.34260710458722219"]
radii = iv.mpf('1e-17')
roots = []
for low in root_lows:
    lower = iv.mpf(low)
    upper = lower + radii
    roots.append(iv.mpf([lower.a, upper.b]))

degree = 3
max_t = degree * sum(x.b for x in roots)
K = 420
error = iv.exp(iv.pi * max_t / 2) / (2**K)
assert error < iv.mpf('1e-30')
weights = []
logs = []
binom_tail = 2**K
for j in range(K):
    binom_tail -= comb(K, j)
    weights.append(iv.mpf((-1)**j * binom_tail) / (2**K) / iv.sqrt(2*j+1))
    logs.append(iv.log(2*j+1))


def theta(t):
    """Argument of the completion factor, modulo full turns."""
    return (t / 2) * iv.log(4 / iv.pi) + iv.loggamma(iv.mpc(iv.mpf(3)/4, t/2)).imag


def beta_at(t):
    b = iv.mpc(0)
    for logn, weight in zip(logs, weights):
        arg = t * logn
        b += weight * iv.mpc(iv.cos(arg), -iv.sin(arg))
    return b + iv.mpc(iv.mpf([-1,1])*error, iv.mpf([-1,1])*error)


for low, interval in zip(root_lows, roots):
    left, right = iv.mpf(low), iv.mpf(low)+radii
    # Completed beta is real everywhere on the line. Positive archimedean
    # amplitude can be removed without changing either sign or the zeros.
    def hardy(t):
        phase = theta(t)
        return (iv.mpc(iv.cos(phase), iv.sin(phase))*beta_at(t)).real
    assert hardy(left)*hardy(right) < 0

# Integral frequency combinations evaluated directly from their beta series.
# Integral weights and root intervals cover round-off and uncertainty in all roots.
minimum = None
number = 0
for ks in product(range(-degree, degree+1), repeat=len(roots)):
    if not any(ks) or next(k for k in ks if k) < 0 or sum(map(abs, ks)) == 1:
        continue
    t = abs(sum(k*x for k,x in zip(ks,roots)))
    assert t > 0
    b = beta_at(t)
    lower = max(abs(b.real).a, abs(b.imag).a)
    assert lower > 0, (ks, t, b)
    minimum = lower if minimum is None or lower < minimum else minimum
    number += 1

bound = (2 * iv.cos(iv.pi/(degree+2)) * iv.sqrt(2/iv.pi)
         * sum(1/iv.sqrt(iv.mpf(1)/4+t*t) for t in roots))
print("Number of positive-frequency representatives checked:", number)
print("Smallest certified nonresonance lower bound:", minimum)
print("One-sided oscillation constant interval:", bound)
