"""Check the exact adjoint against the atomic sum for the original fields."""
import math
from collections import defaultdict

import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq

mp.mp.dps = 35
A0 = math.pi / 2


def signed_atoms(max_x):
    """Jumps of U(pi*x/2) - psi_4(x)."""
    atoms = defaultdict(float)
    k = 1
    while True:
        rho = mp.zetazero(k)
        location = float(rho.imag) / A0
        if location > max_x:
            break
        w = 2 * (mp.pi / 2) ** (-rho) * mp.gamma(rho) * mp.cos(mp.pi * rho / 2)
        atoms[location] += float(mp.im(w))
        k += 1
    for p in range(3, math.floor(max_x) + 1, 2):
        if any(p % q == 0 for q in range(2, math.isqrt(p) + 1)):
            continue
        n = p
        while n <= max_x:
            atoms[float(n)] -= (1 if n % 4 == 1 else -1) * math.log(p)
            n *= p
    return sorted(atoms.items())


def weight(v):
    return max(0.0, 1.0 - v * v) ** 5


def compare(y, scale, a):
    def s(v):
        return y + v / scale

    def g(v):
        return scale * math.log1p(math.exp(-a * s(v)))

    def jac(v):
        r = math.exp(-a * s(v))
        return 1 - a * r / (1 + r)

    def b(v):
        return math.exp(a * s(v)) / scale

    x_max = math.exp(s(1.0))
    atoms = signed_atoms(x_max + x_max ** (1 - a) + 1)
    lhs = 0.0
    for t, c in atoms:
        r = brentq(lambda z: z + z ** (1 - a) - t, 0, t, xtol=1e-14)
        lo = max(-1.0, scale * (math.log(r) - y))
        hi = min(1.0, scale * (math.log(t) - y))
        if lo < hi:
            lhs += c * quad(lambda v: weight(v) * b(v) * math.exp(-s(v) / 2),
                            lo, hi, epsabs=5e-14)[0]

    def integrand(w):
        v = brentq(lambda v: v + g(v) - w, -20, 20, xtol=1e-14)
        adjoint = weight(v) * b(v) * math.exp(g(v) / (2 * scale)) / jac(v)
        adjoint -= weight(w) * b(w)
        x = math.exp(s(w))
        field = sum(c for t, c in atoms if t <= x)
        return field * math.exp(-s(w) / 2) * adjoint

    left, right = -1.0, 1 + g(1.0)
    points = {-1 + g(-1.0), 1.0}
    points.update(scale * (math.log(t) - y) for t, c in atoms)
    points = sorted(p for p in points if left < p < right)
    rhs = quad(integrand, left, right, points=points, epsabs=5e-13,
               limit=1000)[0]
    error = abs(lhs - rhs)
    assert error < 1e-11 and abs(lhs) > 1e-7, (lhs, rhs)
    return lhs, rhs, error


if __name__ == "__main__":
    for params in ((3.0, 2.5, 0.2), (3.5, 3.0, 0.3), (3.8, 3.5, 0.45)):
        left, right, err = compare(*params)
        print(f"y,L,a={params}, atoms={left:.12f}, adjoint={right:.12f}, "
              f"absolute error={err:.2e}")
