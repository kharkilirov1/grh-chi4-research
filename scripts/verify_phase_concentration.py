#!/usr/bin/env python3
"""Check the phase-concentration package and reproduce its finite controls.

Source-only mode uses only the Python standard library. It checks complete
manifest coverage, source provenance, every declared case grid, exact rational
and formal-logarithm arithmetic, and independently reconstructed finite scalar
values. Full mode removes all four copied JSON outputs before recomputing them
in an isolated directory. Neither mode proves an infinite-range analytic claim
or boundedness of the original arithmetic family at phase zero.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = 'continuation/2026-11-29_phase_concentration_audit'
PROGRAMS = (
    ('average', 'check_phase_average.py', 'phase_average_checks.json'),
    ('exterior', 'check_exterior_limit.py', 'exterior_limit_checks.json'),
    ('scaling', 'check_phase_scaling.py', 'phase_scaling_checks.json'),
    ('numeric', 'check_phase_numeric.py', 'phase_numeric_checks.json'),
)
NUMERIC_REFERENCES = {
    100: ('0.004591303451370676', '0.28377682853753283'),
    1000: ('0.00604964391422457', '0.35362030569051395'),
    22027: ('0.006616019202707166', '0.4039970803867272'),
    65536: ('0.006628320007189915', '0.4153484038347247'),
}
getcontext().prec = 100


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def number(value):
    require(not isinstance(value, bool), 'Boolean used as a numerical value')
    result = Decimal(str(value))
    require(result.is_finite(), 'Nonfinite numerical value')
    return result


def close(left, right, label, absolute='1e-60', relative='0'):
    left, right = number(left), number(right)
    difference = abs(left-right)
    limit = number(absolute)+number(relative)*max(abs(left), abs(right))
    require(difference <= limit, 'Numerical comparison failed: '+label)
    return difference


def floating(left, right, label, tolerance='1e-11'):
    return close(left, right, label, absolute=tolerance, relative=tolerance)


def records(rows, keys, expected, label):
    keys = (keys,) if isinstance(keys, str) else keys
    indexed = {tuple(row[key] for key in keys): row for row in rows}
    expected = {(key,) for key in expected} if len(keys) == 1 else set(expected)
    require(len(indexed) == len(rows) and set(indexed) == expected,
            'Unexpected or duplicated coverage: '+label)
    return indexed


def read_json(path):
    def unique_pairs(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, 'Duplicate JSON key: '+key)
            result[key] = value
        return result

    def reject_constant(value):
        raise ValueError('Nonfinite JSON constant: '+value)
    result = json.loads(Path(path).read_text(encoding='utf-8'),
                        object_pairs_hook=unique_pairs, parse_constant=reject_constant)

    def finite_tree(value):
        if isinstance(value, dict):
            for child in value.values():
                finite_tree(child)
        elif isinstance(value, list):
            for child in value:
                finite_tree(child)
        elif isinstance(value, float):
            require(math.isfinite(value), 'Nonfinite JSON number')
    finite_tree(result)
    return result


def check_manifest():
    directory = ROOT/PACKAGE
    manifest = directory/'SHA256SUMS.txt'
    checked = set()
    require(directory.is_dir() and manifest.is_file(), 'Missing phase-concentration package manifest')
    for path in directory.rglob('*'):
        require(not path.is_symlink(), 'Symlinks are not accepted in the audit package')
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected, relative = line.split('  ', 1)
        name = PurePosixPath(relative)
        require(re.fullmatch('[0-9a-f]{64}', expected) is not None, 'Malformed manifest hash')
        require(not name.is_absolute() and '..' not in name.parts and '\\' not in relative,
                'Invalid manifest path')
        path = (directory/relative).resolve()
        require(directory.resolve() in path.parents, 'Manifest path escaped package')
        require(relative not in checked and relative != 'SHA256SUMS.txt',
                'Duplicate or self-referential manifest path')
        require(path.is_file() and digest(path) == expected, 'SHA-256 mismatch: '+relative)
        checked.add(relative)
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
              if p.is_file() and p != manifest and '__pycache__' not in p.parts}
    require(bool(checked) and actual == checked, 'Package manifest does not cover every file')
    for subdir, script, output in PROGRAMS:
        for filename in (script, output, 'EXPECTATIONS.md'):
            require(subdir+'/'+filename in checked, 'Missing finite-control source: '+filename)
    return {'package': PACKAGE, 'files': len(checked), 'status': 'PASSED',
            'manifest_sha256': digest(manifest)}


def check_provenance(report, location, script, field='script_sha256'):
    require(report['expectations_sha256'] == digest(location/'EXPECTATIONS.md')
            and report[field] == digest(location/script), 'Source hashes do not match: '+script)


def false_flags(report, names):
    for name in names:
        require(report[name] is False, 'Unexpected analytic or archival claim: '+name)


def compare_fields(row, old, fields, label, binary=False):
    for field in fields:
        (floating if binary else close)(row[field], old[field], label+' saved '+field)


def high_precision_identity(row, fields, residual, tolerance='1e-60'):
    difference = close(row[fields[0]], row[fields[1]], 'Independent high-precision routes',
                       absolute=tolerance)
    require(0 <= number(row[residual]) < number(tolerance), 'Large reported residual')
    close(row[residual], difference, 'Residual agrees with displayed route values', absolute=tolerance)


def float_residual(row, residual, left, right, ceiling):
    difference = abs(number(row[left])-number(row[right]))
    require(0 <= number(row[residual]) < number(ceiling), 'Large finite residual: '+residual)
    close(row[residual], difference, 'Residual arithmetic: '+residual, absolute='2e-15')


def decimal_atan(x):
    term, result, k = x, x, 1
    while True:
        term *= -x*x
        change = term/(2*k+1)
        result += change
        if abs(change) < Decimal('1e-105'):
            return result
        k += 1


# Finite numerical consistency only; these values are not interval certificates.
PI = 16*decimal_atan(Decimal(1)/5)-4*decimal_atan(Decimal(1)/239)


@lru_cache(None)
def factors(n):
    result = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        result[n] = result.get(n, 0)+1
    return result


def mobius(n):
    data = factors(n)
    return 0 if any(e > 1 for e in data.values()) else (-1)**len(data)


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


@lru_cache(None)
def mangoldt(n):
    data = factors(n)
    return number(next(iter(data))).ln() if len(data) == 1 else Decimal(0)


def decimal_fraction(q):
    return number(q.numerator)/q.denominator


def wave(t):
    return 1 if math.floor(t) % 4 in (0, 3) else -1


@lru_cache(None)
def periodic_model(D):
    T = number(D).ln()
    weights = {n: number(mobius(n)*chi(n))*(number(D)/n).ln()/(T*n)
               for n in range(1, D) if mobius(n)*chi(n)}
    jumps = {}
    for n, weight in weights.items():
        for k in range(1, 4*n, 2):
            position = Fraction(k, n)
            jumps[position] = jumps.get(position, Decimal(0))-2*weight*chi(k)
    periodic = sum((weights[m]*weights[n]*chi(m*n)*math.gcd(m, n)**2/(m*n)
                    for m in weights for n in weights), Decimal(0))
    return T, weights, jumps, periodic


def direct_correlation(D, t):
    _, weights, jumps, _ = periodic_model(D)
    points = sorted({Fraction(0), Fraction(4), *jumps, *((x-t) % 4 for x in jumps)})
    total = Decimal(0)
    for left, right in zip(points, points[1:]):
        mid = (left+right)/2
        change = sum((weight*(wave(n*(mid+t))-wave(n*mid))
                      for n, weight in weights.items()), Decimal(0))
        total += change**2*decimal_fraction(right-left)/4
    return total


def jump_phase_mean(D):
    T, _, jumps, _ = periodic_model(D)
    a, delta = Decimal(1)/D, T.ln().sqrt()/T**2
    total = sum((v*v for v in jumps.values()), Decimal(0))*(delta/a).ln()/16
    for x, jx in jumps.items():
        for y, jy in jumps.items():
            shift = (x-y) % 4
            if not shift:
                continue
            d = decimal_fraction(shift)
            if d < delta:
                low = max(a, d)
                total += jx*jy*((delta/low).ln()+d*(1/delta-1/low))/8
    return total


def fourier_periodic_partial(D, cutoff):
    T = number(D).ln()
    weights = {n: number(mobius(n))*(number(D)/n).ln()
               for n in range(1, D, 2) if mobius(n)}
    total = Decimal(0)
    for k in range(1, cutoff+1, 2):
        coefficient = 4*sum((v for n, v in weights.items() if k % n == 0), Decimal(0))/(PI*k*T)
        total += coefficient**2/2
    return total


def check_average(saved, fresh, location):
    require(fresh['status'] == 'PASSED_FINITE_CONTROLS' and fresh['precision_decimal_digits'] == 80
            and number(fresh['tolerance']) == number('1e-60'), 'Phase-average metadata changed')
    false_flags(fresh, ('infinite_phase_limit_machine_verified',
                        'arithmetic_phase_zero_bounded_subsequence_proved'))
    check_provenance(fresh, location, 'check_phase_average.py')
    cases = {(D, str(t)) for D in (5, 10, 24) for t in
             (Fraction(1, 7*D), Fraction(1, 3*D), Fraction(1, 2*D), Fraction(1, D), Fraction(2, D))}
    new = records(fresh['correlation_checks'], ('D', 'shift'), cases, 'phase correlations')
    old = records(saved['correlation_checks'], ('D', 'shift'), cases, 'saved phase correlations')
    for key, row in new.items():
        high_precision_identity(row, ('direct', 'jump_formula'), 'residual')
        close(row['direct'], direct_correlation(key[0], Fraction(key[1])), 'Rational-cell correlation')
        compare_fields(row, old[key], ('direct', 'jump_formula'), 'phase correlation')
    new = records(fresh['integrated_mean_checks'], 'D', (5, 10), 'integrated phase means')
    old = records(saved['integrated_mean_checks'], 'D', (5, 10), 'saved integrated phase means')
    for (D,), row in new.items():
        high_precision_identity(row, ('direct_cells', 'jump_formula'), 'residual')
        close(row['direct_cells'], jump_phase_mean(D), 'Phase mean reconstructed with Decimal')
        compare_fields(row, old[(D,)], ('direct_cells', 'jump_formula'), 'integrated phase mean')
    new = records(fresh['spectral_enclosures'], 'D', (5, 10, 24), 'spectral phase means')
    old = records(saved['spectral_enclosures'], 'D', (5, 10, 24), 'saved spectral phase means')
    for (D,), row in new.items():
        _, _, jumps, periodic = periodic_model(D)
        require(row['fourier_cutoff'] == 16*D and row['jump_count'] == len(jumps), 'Spectral coverage changed')
        close(row['periodic_mean'], periodic, 'Independent periodic Gram value')
        close(row['phase_mean'], jump_phase_mean(D), 'Independent jump-correlation phase mean')
        close(row['positive_tail_budget'], D*(periodic-fourier_periodic_partial(D, 16*D)),
              'Positive Fourier tail budget')
        partial, tail, mean = (number(row[k]) for k in ('partial_fourier_energy', 'positive_tail_budget', 'phase_mean'))
        require(0 <= partial <= mean+number('1e-60') and tail >= 0
                and mean <= partial+tail+number('1e-60'), 'Finite spectral enclosure failed')
        compare_fields(row, old[(D,)], ('phase_mean', 'partial_fourier_energy', 'positive_tail_budget',
                                        'periodic_mean'), 'spectral phase mean')
    cases = (2, 3, 10, 50, 100, 1000)
    new = records(fresh['arithmetic_checks'], 'x', cases, 'elementary arithmetic')
    old = records(saved['arithmetic_checks'], 'x', cases, 'saved elementary arithmetic')
    for (x,), row in new.items():
        high_precision_identity(row, ('factorial_log', 'convolution'), 'residual')
        close(row['factorial_log'], number(math.factorial(x)).ln(), 'Factorial logarithm')
        close(row['harmonic_error'], sum((mangoldt(n)/n for n in range(2, x+1)), Decimal(0))-number(x).ln(),
              'Elementary harmonic sum')
        close(row['weighted_square_error'], sum((mangoldt(n)**2/n for n in range(3, x+1, 2)), Decimal(0))
              -number(x).ln()**2/2, 'Weighted prime-square sum')
        close(row['weighted_square_error_bound'], 8*number(x).ln()+17, 'Weighted prime-square bound')
        require(abs(number(row['harmonic_error'])) <= 4 and abs(number(row['weighted_square_error']))
                <= number(row['weighted_square_error_bound']), 'Elementary finite arithmetic bound failed')
        compare_fields(row, old[(x,)], ('factorial_log', 'convolution', 'harmonic_error',
                                        'weighted_square_error', 'weighted_square_error_bound'), 'arithmetic')
    new = records(fresh['generic_bump_checks'], 'D', (16, 100, 1000), 'auxiliary bumps')
    old = records(saved['generic_bump_checks'], 'D', (16, 100, 1000), 'saved auxiliary bumps')
    for (D,), row in new.items():
        for key, expected in (('periodic_mean_times_T_squared', Fraction(1, 2*D)),
                              ('anchored_energy_times_T_squared', Fraction(D, 8)),
                              ('mean_phase_upper_bound_times_T_squared', Fraction(1, 2))):
            require(Fraction(row[key]) == expected == Fraction(old[(D,)][key]), 'Exact bump arithmetic changed')
        require(row['scope'] == 'auxiliary even periodic bump, not the arithmetic family', 'Bump scope changed')
    return {'correlations': 15, 'integrated_means': 2, 'spectral_enclosures': 3,
            'arithmetic_cases': 6, 'exact_bump_cases': 3, 'tolerance': '1e-60',
            'scope': 'Finite Decimal reconstructions and high-precision diagnostics, not interval certificates'}


@lru_cache(None)
def low_frequency_energy(N):
    psi, result = Decimal(0), Decimal(0)
    for k in range(1, N+1):
        psi += chi(k)*mangoldt(k)
        if k < N:
            result += psi**2/(k*(k+1))
    return result+psi**2/N


def check_exterior(saved, fresh, location):
    require(fresh['status'] == 'PASSED_FINITE_CONTROLS' and fresh['precision_decimal_digits'] == 80
            and number(fresh['low_identity_tolerance']) == number('1e-65'), 'Exterior metadata changed')
    false_flags(fresh, ('infinite_exterior_limit_machine_proved', 'unknown_inner_energy_bounded',
                       'classical_prime_counting_constant_numerically_certified',
                       'cutoff_table_is_exterior_energy_measurement'))
    check_provenance(fresh, location, 'check_exterior_limit.py', field='source_sha256')
    new = records(fresh['low_frequency_identities'], 'N', (10, 25, 50, 100), 'exterior low frequencies')
    old = records(saved['low_frequency_identities'], 'N', (10, 25, 50, 100), 'saved exterior low frequencies')
    for (N,), row in new.items():
        high_precision_identity(row, ('gram', 'step_integral_with_endpoint'), 'absolute_residual', '1e-65')
        close(row['gram'], low_frequency_energy(N), 'Independent exact-step low-frequency energy', absolute='1e-65')
        compare_fields(row, old[(N,)], ('gram', 'step_integral_with_endpoint'), 'low-frequency energy')
    cases = tuple(str(D) for D in (22027, 65536, 262144, 1048576, 4294967296, 18446744073709551616))
    new = records(fresh['cutoff_majorants'], 'D', cases, 'exterior cutoffs')
    old = records(saved['cutoff_majorants'], 'D', cases, 'saved exterior cutoffs')
    for (Ds,), row in new.items():
        D = int(Ds)
        T = math.log(D)
        N = math.floor(T*T*math.log(T))
        delta = math.sqrt(math.log(T))/(T*T)
        require(row['N'] == N and T >= 10 and 3 <= N < D, 'Invalid exterior frequency split')
        low = float(low_frequency_energy(N))
        high = 8*math.log(N)/(N*T*T)*(delta**-2+math.pi**2/96)
        remainder = 24/(D*T*T)*(delta**-2+math.pi**2/96)
        removed = math.pi**2*delta/4
        epsilon = math.sqrt(low/T**2)+math.sqrt(high)+math.sqrt(remainder)
        expected = {'T': T, 'delta': delta, 'low_energy_before_T_squared': low,
                    'low_squared_norm': low/T**2, 'high_squared_norm_majorant': high,
                    'remainder_squared_norm_majorant': remainder,
                    'G_deleted_interval_majorant': removed, 'g_minus_G_norm_majorant': epsilon,
                    'exterior_energy_minus_one_absolute_majorant': 2*epsilon+epsilon**2+removed}
        require(0 <= low <= 18*N, 'Finite low-frequency elementary bound failed')
        for field, value in expected.items():
            require(number(row[field]) >= 0, 'Negative exterior majorant')
            floating(row[field], value, 'Reconstructed exterior '+field)
        compare_fields(row, old[(Ds,)], expected, 'exterior cutoff', binary=True)
    return {'low_frequency_cases': 4, 'cutoff_majorants': 6, 'low_identity_tolerance': '1e-65',
            'scope': 'Finite split and scalar bounds; cutoff table does not measure actual exterior energy'}


def add_formal(result, term, multiplier=Fraction(1)):
    for p, value in term.items():
        result[p] = result.get(p, Fraction(0))+multiplier*value
        if result[p] == 0:
            del result[p]
    return result


def formal_log(x):
    x = Fraction(x)
    require(x > 0, 'Invalid formal logarithm')
    result = {p: Fraction(v) for p, v in factors(x.numerator).items()}
    return add_formal(result, {p: Fraction(v) for p, v in factors(x.denominator).items()}, Fraction(-1))


def formal_digest(expr):
    data = {str(p): str(expr[p]) for p in sorted(expr)}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


@lru_cache(None)
def formal_family(D, t, exclude=1):
    result = {}
    for n in range(1, math.floor(D)+1, 2):
        if math.gcd(n, exclude) == 1 and mobius(n):
            add_formal(result, formal_log(D/n), Fraction(mobius(n)*chi(n)*wave(n*t), n))
    return result


def symbolic_row(row, old, expected, label):
    hashed = formal_digest(expected)
    require(row['left_sha256'] == row['right_sha256'] == hashed
            and old['left_sha256'] == old['right_sha256'] == hashed
            and row['nonzero_difference_coefficients'] == old['nonzero_difference_coefficients'] == 0
            and row['coefficient_count'] == old['coefficient_count'] == len(expected),
            'Exact formal-logarithm certificate failed: '+label)


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def finite_step(t):
    return sum((Fraction((-1)**n*wave(n*t), n*(n+1)) for n in range(1, 10)), Fraction(0))


def check_scaling(saved, fresh, location):
    require(fresh['status'] == 'PASSED_EXACT_FINITE_CHECKS'
            and fresh['arithmetic'] == 'fractions and symbolic rational coefficients of log(prime)',
            'Scaling metadata changed')
    false_flags(fresh, ('floating_point_used', 'infinite_uniform_bound_proved', 'new_lean_declarations',
                       'original_user_zip_checked'))
    check_provenance(fresh, location, 'check_phase_scaling.py')
    primes = (3, 5, 7, 11)
    new = records(fresh['wave_cases'], ('p', 'n'), {(p, n) for p in primes for n in range(1, 23)}, 'wave averaging')
    old = records(saved['wave_cases'], ('p', 'n'), set(new), 'saved wave averaging')
    point_count = 0
    for (p, n), row in new.items():
        points = sorted({Fraction(0), Fraction(17, 1009), Fraction(1, 3), Fraction(1), Fraction(3),
                         Fraction(4, 5), Fraction(4), Fraction(1, n), Fraction(3, n)})
        require(row['tested_phases'] == old[(p, n)]['tested_phases'] == [str(t) for t in points]
                and Fraction(row['maximum_absolute_residual']) == 0, 'Wave phase coverage changed')
        for t in points:
            left = sum((Fraction(wave(n*(t+Fraction(4*j, p))), p) for j in range(p)), Fraction(0))
            right = Fraction(wave(n*t)) if n % p == 0 else Fraction(chi(p)*wave(p*n*t), p)
            require(left == right, 'Independent exact rational wave identity failed')
        point_count += len(points)
    Ds = ('2', '5', '11', '50', '100', '201/2')
    ts = ('0', '17/1009', '1/3', '1', '3', '4/5')
    cases = {(p, D, t) for p in primes for D in Ds for t in ts}
    new = records(fresh['single_prime_identity_cases'], ('p', 'D', 't'), cases, 'single-prime scales')
    old = records(saved['single_prime_identity_cases'], ('p', 'D', 't'), cases, 'saved single-prime scales')
    for (p, Ds_, ts_), row in new.items():
        D, t = Fraction(Ds_), Fraction(ts_)
        rhs = add_formal(dict(formal_family(D, p*t, p)), formal_family(D/p, p*t, p), Fraction(-1))
        rhs = {k: value*Fraction(chi(p), p) for k, value in rhs.items()}
        symbolic_row(row, old[(p, Ds_, ts_)], rhs, 'single prime')
    Ms, multi_Ds = (15, 21, 35, 105), ('5', '30', '100', '201/2')
    cases = {(M, D, t) for M in Ms for D in multi_Ds for t in ('0', '17/1009', '1/3')}
    new = records(fresh['multiple_prime_identity_cases'], ('M', 'D', 't'), cases, 'multiple-prime scales')
    old = records(saved['multiple_prime_identity_cases'], ('M', 'D', 't'), cases, 'saved multiple-prime scales')
    for (M, Ds_, ts_), row in new.items():
        D, t, rhs = Fraction(Ds_), Fraction(ts_), {}
        for d in divisors(M):
            add_formal(rhs, formal_family(D/d, M*t, M), Fraction(chi(M)*mobius(d), M))
        symbolic_row(row, old[(M, Ds_, ts_)], rhs, 'multiple primes')
    cases = {(M, D, n) for M in (15, 21, 35) for D in multi_Ds for n in range(1, math.floor(Fraction(D))+1)}
    new = records(fresh['trapezoid_weight_cases'], ('M', 'D', 'n'), cases, 'trapezoid weights')
    old = records(saved['trapezoid_weight_cases'], ('M', 'D', 'n'), cases, 'saved trapezoid weights')
    for (M, Ds_, n), row in new.items():
        D, rhs = Fraction(Ds_), {}
        for d in divisors(M):
            if n*d <= D:
                add_formal(rhs, formal_log(D/(n*d)), Fraction(mobius(d)))
        p, q = sorted(factors(M))
        y = D/n
        trapezoid = {} if y <= 1 or y >= p*q else formal_log(y if y <= p else p if y <= q else Fraction(p*q)/y)
        require(rhs == trapezoid, 'Independent trapezoid identity failed')
        symbolic_row(row, old[(M, Ds_, n)], rhs, 'trapezoid')
    cases = {(M, D, n) for M in Ms for D in multi_Ds for n in range(1, math.floor(Fraction(D)/M)+1)}
    new = records(fresh['annular_low_cancellation_cases'], ('M', 'D', 'n'), cases, 'annular cancellation')
    old = records(saved['annular_low_cancellation_cases'], ('M', 'D', 'n'), cases, 'saved annular cancellation')
    for (M, Ds_, n), row in new.items():
        total = {}
        for d in divisors(M):
            add_formal(total, formal_log(Fraction(Ds_)/(n*d)), Fraction(mobius(d)))
        require(not total and row['nonzero_weight_coefficients'] == old[(M, Ds_, n)]['nonzero_weight_coefficients'] == 0,
                'Exact low annular cancellation failed')
    cases = {(p, s, t) for p in (3, 5, 7) for s in ('0', '1/7', '17/31') for t in ('1/17', '2/7', '1', '3/2')}
    new = records(fresh['orbit_variance_cases'], ('p', 's', 't'), cases, 'orbit variance')
    old = records(saved['orbit_variance_cases'], ('p', 's', 't'), cases, 'saved orbit variance')
    for (p, ss, ts_), row in new.items():
        s, t = Fraction(ss), Fraction(ts_)
        increments = [finite_step(s+Fraction(4*j, p)+t)-finite_step(s+Fraction(4*j, p)) for j in range(p)]
        mean = sum(increments, Fraction(0))/p
        expected = {'orbit_mean_square': sum((v*v for v in increments), Fraction(0))/p,
                    'projected_square': mean**2,
                    'complement_mean_square': sum(((v-mean)**2 for v in increments), Fraction(0))/p}
        require(expected['orbit_mean_square'] == expected['projected_square']+expected['complement_mean_square'],
                'Exact orbit variance identity failed')
        for field, value in expected.items():
            require(Fraction(row[field]) == Fraction(old[(p, ss, ts_)][field]) == value, 'Orbit scalar changed')
    row = fresh['pointwise_cross_term_counterexample']
    require((row['p'], row['s'], row['t']) == (3, '0', '1/17'), 'Pointwise counterexample changed')
    expected = {'original_increment_square': Fraction(0), 'projected_square': Fraction(1, 142884),
                'complement_square': Fraction(1, 142884), 'cross_term': Fraction(-1, 71442)}
    for field, value in expected.items():
        require(Fraction(row[field]) == value == Fraction(saved['pointwise_cross_term_counterexample'][field]),
                'Pointwise cross term changed')
    cases = {(M, N) for M in (3, 5, 15, 105) for N in (1, 2, 10, 100)}
    new = records(fresh['coherent_kernel_counterexample_cases'], ('M', 'N'), cases, 'coherent kernels')
    old = records(saved['coherent_kernel_counterexample_cases'], ('M', 'N'), cases, 'saved coherent kernels')
    for (M, N), row in new.items():
        D = 4*M*N
        ks = [2*M*ell+1 for ell in range(N, 2*N)]
        require(row['D'] == D and all(Fraction(D, 2) < k < D and math.gcd(k, M) == 1 for k in ks)
                and row['all_prime_projection_outputs'] == 'zero', 'Coherent frequencies changed')
        expected = {'global_average_upper_coefficient_of_pi_squared': Fraction(sum(ks), 16*M*N*N),
                    'global_uniform_coefficient_of_pi_squared': Fraction(3, 16),
                    'phase_zero_energy_lower_bound_when_3_over_D_below_delta': Fraction(N, 6)}
        require(expected['global_average_upper_coefficient_of_pi_squared'] <= Fraction(3, 16),
                'Coherent global scalar bound failed')
        for field, value in expected.items():
            require(Fraction(row[field]) == value == Fraction(old[(M, N)][field]), 'Coherent scalar changed')
    for group, parameter, values, sign in (
        ('actual_family_phase_spike_cases', 'offset_over_D', ('-7/4', '-3/2', '-1/2', '1/2', '3/2', '7/4'), None),
        ('actual_family_spike_increment_cases', 't_times_D', ('1', '3/2', '2'), -2),
    ):
        cases = {(D, value) for D in Ds for value in values}
        new = records(fresh[group], ('D', parameter), cases, group)
        old = records(saved[group], ('D', parameter), cases, 'saved '+group)
        for (Ds_, value), row in new.items():
            D, rhs = Fraction(Ds_), {}
            multiplier = sign if sign is not None else (1 if Fraction(value) < 0 else -1)
            for n in range(1, math.floor(D)+1, 2):
                add_formal(rhs, formal_log(D/n), Fraction(multiplier*mobius(n), n))
            symbolic_row(row, old[(Ds_, value)], rhs, group)
    counts = {'wave_groups': 88, 'wave_point_checks': point_count, 'single_prime_cases': 144,
              'multiple_prime_cases': 48, 'trapezoid_cases': 705, 'annular_low_cancellations': 27,
              'variance_cases': 36, 'coherent_cases': 16, 'actual_spike_cases': 36,
              'actual_spike_increment_cases': 18}
    require(counts == fresh['counts'] == saved['counts'], 'Scaling case counts changed')
    return {'exact_counts': counts, 'scope': 'Exact rational and formal-logarithm finite controls; no limit proof'}


def check_numeric(saved, fresh, location):
    require(fresh['status'] == 'PASSED_FINITE_DIAGNOSTICS' and fresh['precision'] == 'binary64'
            and fresh['sieve_exact_convolution_cases'] == 5000, 'Numerical metadata changed')
    false_flags(fresh, ('infinite_limit_machine_verified', 'uniform_phase_zero_bound_proved', 'tail_interval_certified'))
    check_provenance(fresh, location, 'check_phase_numeric.py')
    for key, expected in (('comparison_tolerance', '2e-10'), ('rational_cell_tolerance', '2e-11'),
                          ('periodic_energy_tolerance', '2e-12')):
        require(number(fresh[key]) == number(expected), 'Numerical tolerance changed')
    # Independent standard-library divisor convolution, including squareful n.
    convolution = [0]*5001
    for d in range(1, 5001):
        for n in range(d, 5001, d):
            convolution[n] += mobius(d)
    require(convolution[1] == 1 and not any(convolution[2:]), 'Independent Mobius convolution failed')
    new = records(fresh['phase_cases'], 'D', NUMERIC_REFERENCES, 'large phase diagnostics')
    old = records(saved['phase_cases'], 'D', NUMERIC_REFERENCES, 'saved large phase diagnostics')
    for (D,), row in new.items():
        T = math.log(D)
        delta = math.sqrt(math.log(T))/T**2
        floating(row['T'], T, 'Numerical T')
        floating(row['delta'], delta, 'Numerical delta')
        require(row['within_previous_T_ge_10_theorem_range'] is (T >= 10), 'Theorem-range label changed')
        event_count = sum((math.floor(delta*n)+1)//2 for n in range(1, D, 2) if mobius(n))
        require(row['events'] == old[(D,)]['events'] == event_count, 'Event coverage changed')
        for field, expected in zip(('reported_phase_zero', 'reported_partial_phase_average'), NUMERIC_REFERENCES[D]):
            require(number(row[field]) == number(expected), 'Previously reported comparison target changed')
        require(number(row['phase_zero']) >= 0 and number(row['periodic_energy']) > 0, 'Negative numerical energy')
        float_residual(row, 'zero_difference', 'phase_zero', 'reported_phase_zero', '2e-10')
        compare_fields(row, old[(D,)], ('phase_zero', 'periodic_energy'), 'large phase diagnostics', binary=True)
        current = records(row['spectral_truncations'], 'cutoff', (8*D, 16*D), 'Fourier cutoffs')
        previous = records(old[(D,)]['spectral_truncations'], 'cutoff', (8*D, 16*D), 'saved Fourier cutoffs')
        for (cutoff,), spectral in current.items():
            partial = number(spectral['spectral_lower_approximation'])
            omitted = number(spectral['unrepresented_periodic_energy'])
            tail = number(spectral['analytic_tail_budget_evaluated_in_float64'])
            require(partial >= 0 and omitted >= -number('2e-12') and tail >= 0,
                    'Negative Fourier energy or tail discrepancy')
            floating(tail, D*max(Decimal(0), omitted), 'Fourier tail-budget formula')
            floating(spectral['diagnostic_upper_approximation'], partial+tail, 'Diagnostic upper arithmetic')
            compare_fields(spectral, previous[(cutoff,)], ('spectral_lower_approximation',
                           'unrepresented_periodic_energy', 'analytic_tail_budget_evaluated_in_float64',
                           'diagnostic_upper_approximation'), 'spectral diagnostic', binary=True)
        lower, higher = current[(8*D,)], current[(16*D,)]
        require(number(higher['spectral_lower_approximation']) >= number(lower['spectral_lower_approximation'])-number('1e-12')
                and number(higher['analytic_tail_budget_evaluated_in_float64']) <=
                number(lower['analytic_tail_budget_evaluated_in_float64'])+number('1e-12'), 'Fourier refinement failed')
        difference = abs(number(higher['spectral_lower_approximation'])-number(row['reported_partial_phase_average']))
        close(row['partial_mean_difference'], difference, 'Partial mean residual arithmetic', absolute='2e-15')
        require(0 <= number(row['partial_mean_difference']) < number('2e-10'), 'Large partial phase mean discrepancy')
        if D <= 1000:
            float_residual(row, 'independent_zero_residual', 'independent_rational_cell_zero', 'phase_zero', '2e-11')
            require(isinstance(row['independent_cell_count'], int) and row['independent_cell_count'] > 0
                    and row['independent_cell_count'] == old[(D,)]['independent_cell_count'], 'Rational-cell coverage changed')
            floating(row['independent_rational_cell_zero'], old[(D,)]['independent_rational_cell_zero'], 'Independent zero integral')
        else:
            require(not any(key.startswith('independent_') for key in row), 'Unsupported independent large-D check claimed')
    new = records(fresh['periodic_energy_checks'], 'D', (10, 30, 100), 'periodic norm checks')
    old = records(saved['periodic_energy_checks'], 'D', (10, 30, 100), 'saved periodic norm checks')
    for (D,), row in new.items():
        float_residual(row, 'residual', 'gcd_jordan_energy', 'rational_cell_energy', '2e-12')
        floating(row['gcd_jordan_energy'], periodic_model(D)[3], 'Independent Decimal periodic Gram norm')
        require(row['cells'] == old[(D,)]['cells'] and isinstance(row['cells'], int) and row['cells'] > 0,
                'Periodic cell coverage changed')
        compare_fields(row, old[(D,)], ('gcd_jordan_energy', 'rational_cell_energy'), 'periodic energy', binary=True)
    return {'phase_cutoffs': list(NUMERIC_REFERENCES), 'independent_zero_cutoffs': [100, 1000],
            'periodic_cutoffs': [10, 30, 100], 'exact_sieve_cases': 5000,
            'scope': 'Binary64 diagnostics; finite Fourier partial means remain lower approximations, not exact means'}


VALIDATORS = {'average': check_average, 'exterior': check_exterior,
              'scaling': check_scaling, 'numeric': check_numeric}


def crosscheck_reports(reports):
    averaged = {row['D']: row['periodic_mean'] for row in reports['average']['spectral_enclosures']}
    numeric = {row['D']: row['gcd_jordan_energy'] for row in reports['numeric']['periodic_energy_checks']}
    floating(averaged[10], numeric[10], 'Periodic energy shared by independent programs')
    return {'independent_periodic_cutoffs': [10], 'tolerance': '1e-11', 'status': 'PASSED'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_phase_concentration')
    args = parser.parse_args()
    output = (ROOT/args.output).resolve()
    if (ROOT/'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True, exist_ok=True)
    report = {
        'started_utc': datetime.now(timezone.utc).isoformat(),
        'analytical_all_D_theorem_machine_verified': False,
        'infinite_bounded_subsequence_verified': False,
        'new_lean_theorems_verified': False,
        'original_user_zip_verified': False,
        'scope': 'Complete package integrity, exact finite arithmetic and named numerical controls',
        'source_checks': [], 'checks': [],
    }
    try:
        report['package'] = check_manifest()
        saved_reports = {}
        for subdir, script, filename in PROGRAMS:
            location = ROOT/PACKAGE/subdir
            saved = read_json(location/filename)
            saved_reports[subdir] = saved
            details = VALIDATORS[subdir](saved, saved, location)
            report['source_checks'].append({'subdir': subdir, 'status': 'PASSED', **details})
        report['saved_crosscheck'] = crosscheck_reports(saved_reports)
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_calculations'] = 'not_run'
        else:
            work = output/'work'
            require(not work.exists(), 'Use a fresh output directory; prior calculations are preserved')
            target = work/PACKAGE
            shutil.copytree(ROOT/PACKAGE, target, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            output_names = {subdir+'/'+filename for subdir, _, filename in PROGRAMS}
            source_hashes = {p.relative_to(target).as_posix(): digest(p) for p in target.rglob('*')
                             if p.is_file() and p.relative_to(target).as_posix() not in output_names}
            for subdir, _, filename in PROGRAMS:
                fresh_path = target/subdir/filename
                fresh_path.unlink()
                require(not fresh_path.exists(), 'Copied report was not removed')
            report['copied_outputs_removed_before_recomputation'] = len(PROGRAMS)
            environment = os.environ.copy()
            environment['PYTHONDONTWRITEBYTECODE'] = '1'
            fresh_reports = {}
            for subdir, script, filename in PROGRAMS:
                location = target/subdir
                fresh_path = location/filename
                require(not fresh_path.exists(), 'Report appeared before its isolated calculation')
                log = output/(Path(script).stem+'.log')
                with log.open('w', encoding='utf-8') as stream:
                    result = subprocess.run([sys.executable, str(location/script)], cwd=location,
                        env=environment, stdout=stream, stderr=subprocess.STDOUT, timeout=300, check=False)
                require(result.returncode == 0, 'Finite calculation failed; inspect '+str(log))
                require(fresh_path.is_file(), 'Calculation produced no fresh JSON report')
                fresh = read_json(fresh_path)
                details = VALIDATORS[subdir](saved_reports[subdir], fresh, location)
                fresh_reports[subdir] = fresh
                report['checks'].append({
                    'script': PACKAGE+'/'+subdir+'/'+script, 'script_sha256': digest(location/script),
                    'status': 'PASSED', 'fresh_report': fresh_path.relative_to(ROOT).as_posix(),
                    'fresh_report_sha256': digest(fresh_path), **details})
                print('PASSED', subdir+'/'+script, flush=True)
            report['fresh_crosscheck'] = crosscheck_reports(fresh_reports)
            for relative, expected in source_hashes.items():
                require((target/relative).is_file() and digest(target/relative) == expected,
                        'A finite program changed a copied input: '+relative)
            check_manifest()
            report['copied_inputs_unchanged'] = True
            report['original_package_unchanged'] = True
            report['status'] = 'PASSED'
    except Exception as error:
        report['status'] = 'FAILED'
        report['error'] = str(error)
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)
    return 1 if report['status'] == 'FAILED' else 0


if __name__ == '__main__':
    raise SystemExit(main())
