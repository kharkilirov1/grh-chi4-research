"""Illustrative floating-point test. External zero lists and primality oracles are unnecessary."""
import argparse
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import expit, loggamma, roots_legendre


def smooth_step(x):
    answer = np.zeros_like(x)
    interior = (0 < x) & (x < 1)
    z = x[interior]
    answer[interior] = expit(-1 / z + 1 / (1 - z))
    answer[x >= 1] = 1
    return answer


def prime_base(n):
    for p in range(2, n + 1):
        if n % p == 0:
            q = n
            while q % p == 0:
                q //= p
            return p if q == 1 else 0
    return 0


def is_proper_power(n):
    for base in range(2, math.isqrt(n) + 1):
        value = base * base
        while value < n:
            value *= base
        if value == n:
            return True
    return False


def ordinates(height, cache):
    mp.mp.dps = 22
    values = [] if cache is None or not cache.exists() else [
        float(s) for s in cache.read_text().splitlines()
    ]
    while not values or values[-1] <= height:
        values.append(float(mp.im(mp.zetazero(len(values) + 1))))
        if cache is not None:
            cache.write_text("".join(f"{v:.15f}\n" for v in values))
    return np.array([t for t in values if t < height])


def decode(scale, ordinates_, order, band=(1, 40)):
    modulus = 8 * scale
    j = np.arange(1, modulus // 2)
    a = 2 * np.pi * (1 + j / modulus)
    nodes, weights = roots_legendre(order)
    u = 1.5 + nodes
    window = smooth_step((u - .5) * 2) * smooth_step((2.5 - u) * 2)
    t = ordinates_[(band[0]*scale < ordinates_) & (ordinates_ < band[1]*scale)]
    density = np.exp(1j * t[:, None] * np.log(scale*u)).sum(axis=0).real
    signal = -2 * weights * window * np.sqrt(scale/u) * density
    samples = np.sin(np.outer(a, scale*u)) @ signal
    n = j.copy()
    sine = np.sin(2*np.pi*np.outer(j, n)/modulus)
    return (4/modulus) * (sine.T @ samples), len(t)


def simple_weights(scale, ordinates_):
    modulus = 8 * scale
    j = np.arange(1, modulus//2)
    xi = 1 + j/modulus
    s = .5 + 1j*ordinates_
    # 2 cos(pi*s/2) = exp(-i*pi*s/2)*(1+exp(i*pi*s)).
    log_core = loggamma(s) - .5j*np.pi*s + np.log1p(np.exp(1j*np.pi*s))
    a = 2*np.pi*xi[:, None]
    u = ordinates_/a/scale
    window = smooth_step(2*(u-.5))*smooth_step(2*(2.5-u))
    samples = (np.exp(log_core - np.log(a)*s).imag * window).sum(axis=1)
    return 4/modulus*np.sin(2*np.pi*np.outer(j,j)/modulus).T @ samples


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scale", type=int, default=10)
    parser.add_argument("--cache", type=Path, help="Optional list of consecutive mpmath zeros from the first onward")
    args = parser.parse_args()
    R = args.scale
    zeros = ordinates(40*R, args.cache)
    fine, count = decode(R, zeros, 1200)
    coarse, _ = decode(R, zeros, 650)
    approx = simple_weights(R, zeros)
    n = np.arange(R,2*R+1)
    bases = [prime_base(int(k)) for k in n]
    truth = np.array([math.log(p) if p else 0 for p in bases])
    def report(label, values):
        mask = np.array([not is_proper_power(int(k)) for k in n])
        recovered = n[(values[n-1] > np.log(n)/2) & mask]
        print(label, "max absolute error", f"{np.max(abs(values[n-1]-truth)):.9g}",
              "recovered primes", recovered.tolist())
        return recovered
    print("R", R, "positive zeros in band", count, "two-quadrature spread",
          f"{np.max(abs(fine[n-1]-coarse[n-1])):.3g}")
    recovered = report("exact Mellin kernels", fine)
    report("original Banks weights", approx)
    reversed_sign = report("negative control: reversed residue", -fine)
    assert list(reversed_sign) != list(recovered)
    assert list(recovered)==[int(k) for k,p in zip(n,bases) if k==p]
    assert np.max(abs(fine[n-1]-coarse[n-1])) < 1e-6
    print("Numerical controls only; no interval certificate is claimed.")


if __name__ == "__main__":
    main()
