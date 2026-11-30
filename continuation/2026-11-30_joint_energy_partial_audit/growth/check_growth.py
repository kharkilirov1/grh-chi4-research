#!/usr/bin/env python3
"""Independent finite checks of §§4–5; no asymptotic or TARGET certificate.

Uses rational log coefficient vectors for (37), high precision only for finite
Abel identities and elementary majorants. The large sign test belongs to the
root audit, so it is deliberately not duplicated here.
"""
from __future__ import annotations
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
import hashlib
import json
import math
import mpmath as mp

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
mp.mp.dps = 70


def sieve(nmax):
    mu = [1] * (nmax + 1)
    prime = [True] * (nmax + 1)
    if nmax >= 1:
        prime[0] = prime[1] = False
    for p in range(2, nmax + 1):
        if prime[p]:
            for n in range(p, nmax + 1, p):
                mu[n] = -mu[n]
                if n > p:
                    prime[n] = False
            for n in range(p * p, nmax + 1, p * p):
                mu[n] = 0
    return mu


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def factor(n):
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def log_vector_ratio(d, n):
    v = defaultdict(int, factor(d))
    for p, k in factor(n).items():
        v[p] -= k
    return {p: k for p, k in v.items() if k}


def madd(out, v, coeff):
    for p, k in v.items():
        out[p] += coeff * k


def exact_tail_identity(D, u, mu):
    # Left side uses the directly evaluated step function.
    left, right = defaultdict(Fraction), defaultdict(Fraction)
    weights = [None] + [log_vector_ratio(D, n) for n in range(1, D + 1)]
    for n in range(1, D + 1):
        a = mu[n] * chi(n)
        z = n * u / D
        K = z.numerator // z.denominator
        S = int(K % 4 in (1, 2))
        madd(left, weights[n], Fraction(-2 * a * S, n))
    # Right side forms each inclusive tail, with rational endpoint comparisons.
    for k in range(1, u.numerator // u.denominator + 1):
        if not chi(k):
            continue
        y = k * D / u
        for n in range(1, D + 1):
            if Fraction(n) >= y:
                madd(right, weights[n], Fraction(-2 * chi(k) * mu[n] * chi(n), n))
    left = {p: v for p, v in left.items() if v}
    right = {p: v for p, v in right.items() if v}
    assert left == right, (D, str(u), left, right)


def mm(q):
    q = Fraction(q)
    return mp.mpf(q.numerator) / q.denominator


def main():
    expectations = HERE / "EXPECTATIONS.md"
    mu = sieve(512)
    a = [mu[n] * chi(n) for n in range(len(mu))]
    M = [0] * len(a)
    for n in range(1, len(a)):
        M[n] = M[n-1] + a[n]
    identity_count = 0
    for D in list(range(2, 46)) + [64, 100, 128]:
        points = {Fraction(1,2), Fraction(1), Fraction(3,2), Fraction(D,3),
                  Fraction(D,2), Fraction(D)}
        for n in range(1, D+1):
            x = Fraction(D, n)  # A jump of the direct S(nu/D) expression.
            points.add(x)
            if x > Fraction(1, 97):
                points.add(x-Fraction(1,97))
            points.add(x+Fraction(1,97))
        for u in sorted(points):
            exact_tail_identity(D, u, mu)
            identity_count += 1

    max_abel_error = mp.mpf(0)
    abel_count = 0
    # Exact partial summation identity, numerical evaluation of log terms.
    for D in [3, 10, 30, 100, 256]:
        points = {Fraction(1), Fraction(D), Fraction(3,2), Fraction(11,10),
                  Fraction(2), Fraction(D*2-1,2), Fraction(D,3)}
        points |= {Fraction(n) for n in range(1,D+1)}
        for y in sorted(q for q in points if 1 <= q <= D):
            fy = lambda z: mp.log(mp.mpf(D)/z)/z
            direct = sum(mp.mpf(a[n])/n*mp.log(mp.mpf(D)/n)
                         for n in range(1,D+1) if n >= y)
            ceil_y = -(-y.numerator // y.denominator)
            lower = -mp.mpf(M[ceil_y-1])*fy(mm(y))
            floor_y = y.numerator // y.denominator
            integral = mp.mpf(0)
            for n in range(floor_y,D):
                l = max(y,Fraction(n))
                r = Fraction(n+1)
                if r > l:
                    integral += M[n]*(fy(mm(l))-fy(mm(r)))
            err = abs(direct-lower-integral)
            max_abel_error = max(max_abel_error,err)
            assert err < mp.mpf("1e-60"), (D,str(y),str(err))
            abel_count += 1

    absolute_count = 0
    max_absolute_ratio = mp.mpf(0)
    sums_count = 0
    for D in [2,3,5,10,30,100,256,512]:
        for j in range(1,101):
            u = Fraction(1)+Fraction((D-1)*j,100)
            direct = mp.mpf(0)
            for n in range(1,D+1):
                z = n*u/D
                K = z.numerator//z.denominator
                S = int(K%4 in (1,2))
                direct -= 2*mp.mpf(a[n])/n*mp.log(mp.mpf(D)/n)*S
            bound = (1+mp.log(mm(u)))**2
            ratio = abs(direct)/bound
            max_absolute_ratio = max(max_absolute_ratio,ratio)
            assert ratio <= 1+mp.mpf("1e-60")
            absolute_count += 1
            s1 = sum(mp.log(mm(u)/k) for k in range(1,int(u)+1))
            s2 = sum(mp.log(mm(u)/k)**2 for k in range(1,int(u)+1))
            assert s1 <= mm(u)
            assert s2 <= 2*mm(u)
            sums_count += 2

    # Check explicit threshold sufficient conditions and the exact positive tail.
    split_checks = 0
    split_rows = []
    for kappa in [mp.mpf("0.01"),mp.mpf("0.1"),mp.mpf("0.5"),
                  mp.mpf(1),mp.mpf(2),mp.mpf(5)]:
        T0 = max(mp.mpf(10),4*(kappa+1)**2)
        for mult in [1,2,10,100]:
            T = T0*mult
            q = mp.log(T)+kappa*mp.sqrt(T)
            assert q <= T/2
            assert mp.sqrt(T)-mp.sqrt(T-q) <= kappa+1
            z = 1+q
            poly = z**4+4*z**3+12*z**2+24*z+24
            assert poly <= 65*(kappa+2)**4*T*T
            split_checks += 3
        split_rows.append({"kappa":str(kappa),"T0":str(T0)})

    inspected = []
    source_dir = BASE/"joint_energy_original_input"/"extracted"
    for name in ["joint_upper_bound.md","verification_report.md", "verification_results.csv",
                 "check_joint_energy.cpp","check_joint_energy_quad.cpp"]:
        f=source_dir/name
        if f.is_file():
            inspected.append({"file":name,"sha256":hashlib.sha256(f.read_bytes()).hexdigest()})
    result={
        "status":"passed", "date":"2026-11-30",
        "expectations_sha256":hashlib.sha256(expectations.read_bytes()).hexdigest(),
        "source_script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "exact_log_vector_tail_identity_count":identity_count,
        "abel_identity_count":abel_count, "abel_max_abs_error":str(max_abel_error),
        "absolute_majorant_diagnostic_count":absolute_count,
        "absolute_majorant_max_ratio":str(max_absolute_ratio),
        "logarithm_sum_majorant_checks":sums_count,
        "split_sufficient_condition_checks":split_checks, "split_threshold_rows":split_rows,
        "inspected_original_files":inspected,
        "large_D_sign_recomputed_here":False,
        "large_D_sign_note":"Root agent runs an independent rigorous interval certificate; not duplicated here.",
        "original_archive_fully_verified_here":False,
        "all_D_machine_proof":False,"TARGET_proved":False,"new_Lean_theorem":False,
        "PNT_estimates_numerically_certified":False,
        "analytic_proof_location":"REPORT_RU.md"
    }
    out=HERE/"growth_checks.json"
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in result.items() if k not in ["inspected_original_files"]},
                     ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
