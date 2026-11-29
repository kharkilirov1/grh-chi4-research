#!/usr/bin/env python3
"""Reproduce two falsification controls for an even-to-odd certificate bridge.

Requires only mpmath. These are high-precision floating calculations, NOT
interval certificates. The convolution counterexample has an independent
exact proof in REPORT.md. Existing project files are neither read nor changed.

The chi4 matrix formula is copied/adapted from the user-provided archive's
probes_v1_v2/check_argon_and_dh.py, build_full; it is included here so that this
control is self-contained. Finite Galerkin values are not continuum bounds
from below. No claim about the truth or falsity of GRH is made.

Usage: python check_interlacing_controls.py [--output results.json]
"""

import argparse
import json
from pathlib import Path

import mpmath as mp


def digits(x, n=35):
    return mp.nstr(x, n)


def convolution_counterexample():
    mp.mp.dps = 100
    rows = []
    scaled = None
    for n in (1, 5, 20):
        H = mp.matrix(n)
        for i in range(n):
            for j in range(n):
                H[i, j] = 1 / (mp.pi * (i + j + mp.mpf("1.5")))
        vals = mp.eigsy(H, eigvals_only=True)
        row = {
            "N": n,
            "h0": digits(vals[0]),
            "h1": digits(vals[1]) if n > 1 else None,
            "hmax": digits(vals[n - 1]),
        }
        rows.append(row)
        if n != 20:
            continue

        tau = mp.mpf("5.71e-37")
        alpha = tau / mp.sqrt(vals[0] * vals[1])
        gram_error = mp.mpf(0)
        for i in range(n):
            ki = mp.pi * (i + mp.mpf(".75"))
            for j in range(n):
                kj = mp.pi * (j + mp.mpf(".75"))
                diff = 1 if i == j else mp.sin(ki - kj) / (ki - kj)
                gc = diff + mp.sin(ki + kj) / (ki + kj)
                target = (1 if i == j else 0) - (-1) ** (i + j) * H[i, j]
                gram_error = max(gram_error, abs(gc - target))
        scaled = {
            "N": n,
            "tau": digits(tau),
            "alpha": digits(alpha),
            "even_lambda0": digits(alpha * vals[0]),
            "even_lambda1": digits(alpha * vals[1]),
            "even_levels_below_1e_minus80": sum(
                alpha * x < mp.mpf("1e-80") for x in vals
            ),
            "even_levels_below_tau": sum(alpha * x < tau for x in vals),
            "odd_negative_levels": n,
            "direct_gram_formula_max_error": digits(gram_error),
            "complement_eigenvalue": digits(alpha),
        }
    return {"dps": 100, "unscaled": rows, "scaled_N20": scaled}


def build_chi4(c_text, nmax, dps):
    """Finite cosine/sine matrices in the archive's log-coordinate basis."""
    mp.mp.dps = dps
    c = mp.mpf(c_text)
    L = mp.log(c)
    w = 2 * mp.pi / L
    gamma_alpha = mp.mpf(".75")
    chi4 = lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0
    sieve = [True] * (int(c) + 1)
    sieve[:2] = [False, False]
    primes = []
    for p in range(2, int(c) + 1):
        if not sieve[p]:
            continue
        for x in range(p * p, int(c) + 1, p):
            sieve[x] = False
        x, k = p, 1
        while x <= c:
            val = chi4(p) ** k
            if val:
                primes.append((mp.log(x), val * mp.log(p) / mp.sqrt(x)))
            x *= p
            k += 1

    def arch_tail(b):
        s1, s2 = mp.mpc(0), mp.mpc(0)
        ratio = mp.exp(-2 * L)
        scale = mp.exp(-2 * gamma_alpha * L)
        for k in range(10000):
            d = 2 * (gamma_alpha + k) - 1j * b
            e = scale * ratio**k
            t1 = e / d
            t2 = e * (L / d + 1 / d**2)
            s1 += t1
            s2 += t2
            if abs(t1) < mp.power(10, -dps - 10):
                break
        else:
            raise RuntimeError("archimedean numerical tail did not converge")
        return s1, s2

    t0 = mp.re(arch_tail(0)[0])
    const = mp.digamma(gamma_alpha) + mp.log(4 / mp.pi) + 2 * t0
    As, Ac, Acy, pS, pC, pY = [], [], [], [], [], []
    for n in range(nmax + 1):
        b = w * n
        t1, t2 = arch_tail(b)
        zz = gamma_alpha + 1j * b / 2
        As.append(mp.im(mp.digamma(zz)) / 2 - mp.im(t1))
        Ac.append(
            -(mp.re(mp.digamma(zz)) - mp.digamma(gamma_alpha)) / 2
            - (mp.re(t1) - t0)
        )
        Acy.append(mp.re(mp.polygamma(1, zz)) / 4 - mp.re(t2))
        pS.append(mp.fsum(weight * mp.sin(b * y) for y, weight in primes))
        pC.append(mp.fsum(weight * mp.cos(b * y) for y, weight in primes))
        pY.append(mp.fsum(weight * y * mp.cos(b * y) for y, weight in primes))

    sign = lambda n: (n > 0) - (n < 0)

    def qel(n, m):
        if n == m:
            k = abs(n)
            return -2 * Ac[k] + const + 2 * Acy[k] / L - 2 * pC[k] + 2 * pY[k] / L
        return -(
            sign(m) * (As[abs(m)] + pS[abs(m)])
            - sign(n) * (As[abs(n)] + pS[abs(n)])
        ) / (mp.pi * (n - m))

    E, O = mp.matrix(nmax + 1), mp.matrix(nmax)
    E[0, 0] = qel(0, 0)
    for m in range(1, nmax + 1):
        E[0, m] = E[m, 0] = mp.sqrt(2) * qel(0, m)
    for n in range(1, nmax + 1):
        for m in range(n, nmax + 1):
            E[n, m] = E[m, n] = qel(n, m) + qel(n, -m)
            O[n - 1, m - 1] = O[m - 1, n - 1] = qel(n, m) - qel(n, -m)
    return E, O, L


def chi4_two_solve_control():
    rows = []
    for n in (20, 40):
        E, O, L = build_chi4("31.25", n, 80)
        C, z = E[1:, 1:], E[1:, 0]
        r = mp.matrix([mp.sqrt(2)] * n)
        W = mp.diag([2 * mp.pi * k / L for k in range(1, n + 1)])
        similarity = W * (C - z * r.T) * (W**-1)
        cz, cr = mp.lu_solve(C, z), mp.lu_solve(C, r)
        h, u, v = (r.T * cz)[0], (z.T * cz)[0], (r.T * cr)[0]
        criterion = (h + mp.sqrt(u * v)) / 2
        rows.append(
            {
                "c": "31.25",
                "N": n,
                "dps": 80,
                "shift_s": "0",
                "rank_one_identity_error": digits(mp.norm(O - similarity)),
                "h": digits(h),
                "sqrt_uv": digits(mp.sqrt(u * v)),
                "sufficient_criterion_value": digits(criterion),
                "sufficient_criterion_lt_1": bool(criterion < 1),
                "finite_even_lambda0": digits(mp.eigsy(E, eigvals_only=True)[0]),
                "finite_odd_lambda0": digits(mp.eigsy(O, eigvals_only=True)[0]),
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("results.json"))
    args = parser.parse_args()
    result = {
        "status": "high_precision_controls_not_interval_certificates",
        "mpmath_version": mp.__version__,
        "counterexample": convolution_counterexample(),
        "chi4_finite_rank_one_control": chi4_two_solve_control(),
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
