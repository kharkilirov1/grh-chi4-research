#!/usr/bin/env python3
"""Independent finite and Arb checks for the prime-ratio contribution.

Requires mpmath 1.3 and python-flint 0.9 (ordinary installed imports).
The infinite tail bound is proved in PRIME_RATIO_AUDIT_RU.md; only its
finite interval evaluation is certified here. No bounded-subsequence
claim is proved by this program.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import platform

import mpmath as mp
import flint
from flint import arb, ctx

mp.mp.dps = 80
ctx.prec = 128
HERE = Path(__file__).resolve().parent


def chi(n: int) -> int:
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def step(n: int) -> int:
    return int(n % 4 in (1, 2))


def sieve(n: int):
    mu = [1] * (n + 1)
    mu[0] = 0
    prime = [True] * (n + 1)
    prime[:2] = [False, False]
    ps = []
    for p in range(2, n + 1):
        if prime[p]:
            ps.append(p)
            for k in range(p, n + 1, p):
                mu[k] = -mu[k]
                if k > p:
                    prime[k] = False
            for k in range(p * p, n + 1, p * p):
                mu[k] = 0
    return mu, ps


@lru_cache(None)
def gamma_cot(k: int):
    terms = []
    for t in range(k, 2 * k, 2):
        jump = int(k % 4 == 1) if t == k else chi(t)
        if jump:
            terms.append(jump * mp.cot(mp.pi * t / (4 * k)))
    return mp.pi * mp.fsum(terms) / (4 * k)


def gamma_period(k: int):
    period = 4 * k
    return mp.fsum((mp.digamma(mp.mpf(j + 1) / period)
                    - mp.digamma(mp.mpf(j) / period)) / period
                   for j in range(1, period)
                   if step(j) and step(j // k))


def arb_gamma_cot(k: int):
    total = arb(0)
    for t in range(k, 2 * k, 2):
        jump = int(k % 4 == 1) if t == k else chi(t)
        if jump:
            total += jump * (arb.pi() * t / (4 * k)).cot()
    return arb.pi() * total / (4 * k)


def arb_gamma_period(k: int):
    period = 4 * k
    total = arb(0)
    for j in range(1, period):
        if step(j) and step(j // k):
            total += ((arb(j + 1) / period).digamma()
                      - (arb(j) / period).digamma()) / period
    return total


def ms(x):
    return mp.nstr(x, 70)


def ball(x):
    return {
        'ball': x.str(65, more=True),
        'lower_rational': str(x.lower().fmpq()),
        'upper_rational': str(x.upper().fmpq()),
        'relative_accuracy_bits': int(x.rel_accuracy_bits()),
    }


def certificate(ps):
    pi = arb.pi()
    beta = pi / 4
    remainder = arb(0)
    reciprocal_correction = arb(0)
    geometric_cot = arb(0)
    geometric_period = arb(0)
    overlaps = []
    for p in ps:
        ch = chi(p)
        remainder += -(1 - arb(ch) / p).log() - arb(ch) / p
        reciprocal_correction += arb(ch) / (p * (p + 1))
        rho = 4 * arb(p) / (pi * pi * (p + 1))
        gc = arb_gamma_cot(p)
        gp = arb_gamma_period(p)
        assert (gc - gp).contains(0), p
        dc, dp = ch * (gc - beta / (2 * p)), ch * (gp - beta / (2 * p))
        assert dc > 0 and dc < arb(9) / (8 * p * p), p
        geometric_cot += rho * dc / 2
        geometric_period += rho * dp / 2
        overlaps.append({'p': p, 'overlap': True})
    first = -(beta.log() - remainder - reciprocal_correction) / (4 * pi)
    center_cot = first - geometric_cot
    center_period = first - geometric_period
    assert (center_cot - center_period).contains(0)
    P = 1000
    tail = (arb(1) / (2 * P) + arb(1) / (P + 1)) / (4 * pi) + arb(9) / (4 * pi * pi * P)
    assert tail < arb('0.000347259372540610')
    low = (center_cot - tail).lower()
    high = (center_cot + tail).upper()
    low2 = (center_period - tail).lower()
    high2 = (center_period + tail).upper()
    assert low > arb(17) / 10000 and high < arb(1) / 400
    assert low2 > arb(17) / 10000 and high2 < arb(1) / 400
    assert low > arb('0.00174119241820586')
    assert high < arb('0.00243571116328710')
    asserted_center = arb('0.002088451790746476596161274194725035')
    assert abs(center_cot - asserted_center) < arb('1e-30')
    return {
        'prime_cutoff': P, 'odd_prime_count': len(ps),
        'precision_bits': ctx.prec, 'python_flint_version': flint.__version__,
        'center_cot': ball(center_cot), 'center_period': ball(center_period),
        'analytic_tail_majorant': ball(tail),
        'L_pr_lower_rational': str(low.fmpq()),
        'L_pr_upper_rational': str(high.fmpq()),
        'k0_lower_rational': str((low * 4 / 3).lower().fmpq()),
        'k0_upper_rational': str((high * 4 / 3).upper().fmpq()),
        'L_pr_lower_decimal': low.str(25, radius=False),
        'L_pr_upper_decimal': high.str(25, radius=False),
        'strict_L_pr_bounds': ['17/10000', '1/400'],
        'strict_k0_bounds': ['17/7500', '1/300'],
        'reported_outer_decimal_bounds_verified': True,
        'all_167_independent_kernel_balls_overlap': all(x['overlap'] for x in overlaps),
        'finite_transcendental_operations_interval_certified': True,
        'infinite_tail_bound_proved_analytically_not_by_code': True,
        'whole_norm_bounded_subsequence_certified': False,
    }


def direct_prime_contribution(D, p, mu):
    T = mp.log(D)
    g = gamma_cot(p)
    total = mp.mpf(0)
    for d in range(1, D // p + 1):
        cd = mu[d] * chi(d) * (1 - mp.log(d) / T)
        cpd = mu[p*d] * chi(p*d) * (1 - mp.log(p*d) / T)
        total += 2 * cd * cpd * g / d
    return total


def weight_prime_contribution(D, p, mu):
    T, h = mp.log(D), mp.log(p)
    return -2 * chi(p) * gamma_cot(p) * mp.fsum(
        mp.mpf(mu[d] ** 2) / d * (T - mp.log(d)) * (T - mp.log(d) - h) / T**2
        for d in range(1, D // p + 1) if d % 2 and d % p)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=HERE/'prime_ratio_checks.json')
    args = parser.parse_args()
    mu, all_ps = sieve(10000)
    ps = [p for p in all_ps if 2 < p <= 1000]
    assert len(ps) == 167
    checks = []
    for k in list(range(1, 102, 2)) + [127, 199, 997, 1009]:
        cot, period = gamma_cot(k), gamma_period(k)
        residue = abs(cot-period)
        d = chi(k) * (cot - mp.pi/(8*k))
        assert residue < mp.mpf('1e-65')
        assert 0 < d < mp.mpf(9)/(8*k*k)
        checks.append({'k':k,'gamma':ms(cot),'period_residual':ms(residue),'d_k':ms(d)})

    density = []
    for p in [3,5,7,11,23,97,997]:
        rho = 4*mp.mpf(p)/(mp.pi**2*(p+1))
        for x in [1,3,10,100,1000,10000]:
            ns = [n for n in range(1,x+1) if n%2 and n%p]
            count = sum(mu[n]**2 for n in ns)
            harmonic = mp.fsum(mp.mpf(mu[n]**2)/n for n in ns)
            ce, he = abs(count-rho*x), abs(harmonic-rho*mp.log(x))
            assert ce <= 6*mp.sqrt(x) and he <= 13
            density.append({'p':p,'x':x,'count_error':ms(ce),'harmonic_error':ms(he)})

    contribution = []
    for D in [10,30,100,400,1000]:
        T = mp.log(D)
        pairs = []
        for p in ps:
            if p>D:break
            direct = direct_prime_contribution(D,p,mu)
            weighted = weight_prime_contribution(D,p,mu)
            rho = 4*mp.mpf(p)/(mp.pi**2*(p+1))
            kp = -mp.mpf(2)/3*chi(p)*rho*gamma_cot(p)
            bound = gamma_cot(p)*(rho*mp.log(p)+26)
            assert abs(direct-weighted) < mp.mpf('1e-60')
            assert abs(direct-kp*T) <= bound
            pairs.append({'p':p,'value':ms(direct),'weight_residual':ms(abs(direct-weighted)),
                          'one_prime_error':ms(abs(direct-kp*T)),'one_prime_bound':ms(bound)})
        total = mp.fsum(mp.mpf(pair['value']) for pair in pairs)
        tails = []
        for P in [3,7,31,101]:
            tail = mp.fsum(mp.mpf(pair['value']) for pair in pairs if pair['p']>P)
            bound = (T+1)*(10/mp.log(P)+mp.mpf(13)/(4*P))
            assert abs(tail) <= bound
            tails.append({'P':P,'tail':ms(tail),'bound':ms(bound)})
        # Both endpoints of the proved k0 interval satisfy the coarse budget.
        # This verifies the implication for every k0 in that interval at these D.
        if T >= 4:
            for endpoint in [mp.mpf(17)/7500,mp.mpf(1)/300]:
                assert abs(total-endpoint*T) < 100*mp.sqrt(T)
        contribution.append({'D':D,'prime_count':len(pairs),'P_pr':ms(total),
                             'pairs':pairs,'tails':tails})

    constant = Fraction(115,3)+54+Fraction(5,2)+Fraction(259,96)
    assert constant == Fraction(3121,32) < 100
    assert 2*(arb(3).log()/9+(arb(3).log()+1)/3) < 2
    result = {
        'status':'PASSED',
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'expectations_sha256':hashlib.sha256((HERE/'EXPECTATIONS.md').read_bytes()).hexdigest(),
        'python_version':platform.python_version(),
        'mpmath_version':mp.__version__,'diagnostic_dps':mp.mp.dps,
        'kernel_checks':checks,'density_checks':density,
        'finite_contributions':contribution,
        'exact_final_error_coefficient':str(constant),
        'infinite_constant_certificate':certificate(ps),
        'infinite_prime_ratio_asymptotic_machine_verified':False,
        'bounded_original_energy_subsequence_proved':False,
        'received_original_report_or_zip':False,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    cert=result['infinite_constant_certificate']
    print(json.dumps({'status':'PASSED','kernel_cases':len(checks),
        'density_cases':len(density),'finite_D_cases':len(contribution),
        'odd_prime_count':cert['odd_prime_count'],
        'L_pr_interval':[cert['L_pr_lower_decimal'],cert['L_pr_upper_decimal']],
        'strict_k0_bounds':cert['strict_k0_bounds']},ensure_ascii=False))


if __name__=='__main__':
    main()
