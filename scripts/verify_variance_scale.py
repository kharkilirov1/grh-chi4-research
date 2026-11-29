#!/usr/bin/env python3
"""Verify the variance/scale audit package and reproduce its finite controls.

The analytical tail theorem, scale estimates and infinite-family target are
outside this runner's scope. Calculations use isolated copies and must produce
fresh JSON after the corresponding saved report has been removed.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from fractions import Fraction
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
PACKAGE = 'continuation/2026-11-29_variance_scale_audit'
PROGRAMS = (
    ('check_first_answer_numbers.py', 'first_answer_numeric_checks.json'),
    ('check_laplace_kernel.py', 'laplace_kernel_checks.json'),
)
NUMERIC_CUTOFFS = (200, 400, 800, 1600, 3200, 6400)
TAIL_CUTOFFS = (2, 3, 4, 10, 100, 400)
getcontext().prec = 90


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def number(value):
    result = Decimal(str(value))
    require(result.is_finite(), 'Nonfinite numerical result')
    return result


def close(left, right, label, absolute='1e-55', relative='0'):
    left, right = number(left), number(right)
    error = abs(left - right)
    limit = number(absolute) + number(relative) * max(abs(left), abs(right))
    require(error <= limit, 'Comparison failed: ' + label)
    return error


def floating(left, right, label):
    return close(left, right, label, absolute='1e-10', relative='1e-10')


def records(rows, cutoffs):
    mapped = {row['D']: row for row in rows}
    require(len(mapped) == len(rows) and set(mapped) == set(cutoffs),
            'Unexpected or duplicated cutoff coverage')
    return mapped


def check_manifest():
    directory = ROOT / PACKAGE
    checked = set()
    manifest = directory / 'SHA256SUMS.txt'
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected, relative = line.split('  ', 1)
        name = PurePosixPath(relative)
        require(re.fullmatch('[0-9a-f]{64}', expected) is not None,
                'Malformed SHA-256 digest')
        require(not name.is_absolute() and '..' not in name.parts
                and '\\' not in relative, 'Invalid manifest path')
        path = (directory / relative).resolve()
        require(directory.resolve() in path.parents, 'Manifest path escaped package')
        require(relative not in checked and relative != 'SHA256SUMS.txt',
                'Duplicate or self-referential manifest entry')
        require(path.is_file() and digest(path) == expected,
                'SHA-256 mismatch: ' + relative)
        checked.add(relative)
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
              if p.is_file() and p != manifest and '__pycache__' not in p.parts}
    require(bool(checked) and actual == checked, 'Incomplete package manifest')
    for script, filename in PROGRAMS:
        require(script in checked and filename in checked,
                'Missing finite verification program or report')
        json.loads((directory / filename).read_text(encoding='utf-8'))
    for note in ('NUMERIC_EXPECTATIONS.md', 'KERNEL_EXPECTATIONS.md'):
        require(note in checked, 'Missing frozen expectations: ' + note)
    return {'package': PACKAGE, 'files': len(checked), 'status': 'PASSED',
            'manifest_sha256': digest(manifest)}


def check_numeric(saved, fresh, target):
    require(fresh['status'] == 'PASSED_FINITE_DIAGNOSTICS', 'Unexpected numerical status')
    require(fresh['infinite_uniform_bound_proved'] is False,
            'Finite controls must not claim an infinite uniform bound')
    require(fresh['expectations_sha256'] == digest(target / 'NUMERIC_EXPECTATIONS.md'),
            'Fresh calculation used another expectations note')
    old = records(saved['signed_unsigned'], NUMERIC_CUTOFFS)
    new = records(fresh['signed_unsigned'], NUMERIC_CUTOFFS)
    maximum_float_difference = Decimal(0)
    for D, row in new.items():
        for label in ('signed', 'unsigned'):
            data, baseline = row[label], old[D][label]
            for field in ('energy', 'mean', 'variance', 'mean_energy', 'mean_energy_fraction'):
                maximum_float_difference = max(maximum_float_difference,
                    floating(data[field], baseline[field], f'D={D} {label} {field}'))
            energy, variance = number(data['energy']), number(data['variance'])
            mean, mean_energy = number(data['mean']), number(data['mean_energy'])
            require(energy > 0 and variance >= 0 and mean_energy >= 0,
                    'Negative or zero finite energy')
            floating(mean_energy, D * mean * mean, 'Constant-mode energy')
            floating(energy, variance + mean_energy, 'Mean/variance decomposition')
            fraction = number(data['mean_energy_fraction'])
            require(0 <= fraction <= 1, 'Invalid mean-energy fraction')
            floating(fraction, mean_energy / energy, 'Mean-energy fraction')
            require(0 <= number(data['decomposition_residual'])
                    <= number('1e-10') * max(Decimal(1), energy),
                    'Large decomposition residual')
            if D in (200, 400):
                high = row['direct_70_dps'][label]
                old_high = old[D]['direct_70_dps'][label]
                for field in ('energy', 'mean', 'variance'):
                    close(high[field], old_high[field], f'70-dps {label} {field}, D={D}')
                close(high['energy'], number(high['variance'])
                      + D * number(high['mean']) ** 2, '70-dps variance identity')
                floating(energy, high['energy'], 'Independent direct-step energy')
                require(0 <= number(row[f'{label}_relative_float_vs_mp_error'])
                        < number('1e-10'), 'Direct and jump routes disagree')
        require(('direct_70_dps' in row) == (D in (200, 400)),
                'Unexpected high-precision cutoff coverage')
        for field in ('signed_ratio', 'unsigned_ratio', 'unsigned_to_signed'):
            maximum_float_difference = max(maximum_float_difference,
                floating(row[field], old[D][field], f'D={D} {field}'))
        log_square = number(D).ln() ** 2
        floating(row['signed_ratio'], number(row['signed']['energy']) * log_square / D**2,
                 'Signed normalization')
        floating(row['unsigned_ratio'], number(row['unsigned']['energy']) * log_square / D**3,
                 'Unsigned normalization')
        floating(row['unsigned_to_signed'], number(row['unsigned']['energy'])
                 / number(row['signed']['energy']), 'Unsigned/signed comparison')

    old_tail = records(saved['tail_majorants'], TAIL_CUTOFFS)
    new_tail = records(fresh['tail_majorants'], TAIL_CUTOFFS)
    for D, row in new_tail.items():
        floor_root = math.isqrt(D**3)
        R = floor_root + (floor_root**2 != D**3) - 1
        require(row['R'] == R, 'Wrong integer tail threshold')
        d, r, H = number(D), number(R), number(D).ln()
        numerator = 75*d/r + 150*d**3/r**2
        original = (300*d/r + 400*d**3/r**2 + 3*d**4/(8*r**3))/H**2
        for field in ('numerator', 'new_bound', 'old_bound', 'old_to_new'):
            close(row[field], old_tail[D][field], 'Saved tail ' + field)
        close(row['numerator'], numerator, 'Tail numerator')
        close(row['new_bound'], numerator/H**2, 'New tail majorant')
        close(row['old_bound'], original, 'Original tail majorant')
        close(row['old_to_new'], original/(numerator/H**2), 'Improvement ratio')
        rational_numerator = Fraction(75*D, R) + Fraction(150*D**3, R**2)
        require(rational_numerator <= (Fraction(375) if D < 4 else Fraction(11700, 49)),
                'Finite tail-constant check failed')
    require(fresh['finite_coefficient_max']['D'] == 2
            and fresh['finite_coefficient_max_D_ge_4']['D'] == 4,
            'Unexpected maximizers of the finite coefficient scan')
    floating(fresh['finite_coefficient_max']['value'], 375, 'Finite maximum')
    floating(fresh['finite_coefficient_max_D_ge_4']['value'], number(11700)/49,
             'Finite maximum for D>=4')

    profile, old_profile = fresh['unsigned_profile'], saved['unsigned_profile']
    for field in ('beta_prime_at_one', 'beta_prime_gamma_identity', 'density',
                  'limiting_energy_constant', 'limiting_mean_constant',
                  'limiting_mean_energy_constant', 'limiting_variance_constant',
                  'limiting_mean_energy_fraction'):
        close(profile[field], old_profile[field], 'Unsigned profile ' + field)
    close(profile['beta_prime_at_one'], profile['beta_prime_gamma_identity'],
          'Independent derivative identity', absolute='1e-60')
    for field in ('beta_prime_independent_residual', 'quadrature_vs_expansion_residual'):
        require(0 <= number(profile[field]) <= number('1e-60'),
                'Large high-precision profile residual')
    energy = number(profile['limiting_energy_constant'])
    mean_energy = number(profile['limiting_mean_energy_constant'])
    variance = number(profile['limiting_variance_constant'])
    require(number('0.00025') < energy < number('0.00035') and variance > 0,
            'Unexpected unsigned-profile constant')
    close(mean_energy, number(profile['limiting_mean_constant'])**2,
          'Unsigned-profile mean square')
    close(energy, mean_energy + variance, 'Unsigned-profile decomposition')
    close(profile['limiting_mean_energy_fraction'], mean_energy/energy,
          'Unsigned-profile mean-energy fraction')
    controls = records(fresh['uniform_239_small_case_controls'], (2, 3))
    old_controls = records(saved['uniform_239_small_case_controls'], (2, 3))
    for D, row in controls.items():
        value = number(row['normalized_total_norm'])
        require(0 < value < number(11700)/49, 'Small-cutoff norm control failed')
        close(value, old_controls[D]['normalized_total_norm'], 'Small-cutoff norm')
    return {'cutoffs': list(NUMERIC_CUTOFFS), 'direct_70_dps_cutoffs': [200, 400],
            'tail_cutoffs': list(TAIL_CUTOFFS),
            'max_saved_float_absolute_difference': str(maximum_float_difference),
            'float_absolute_tolerance': '1e-10', 'float_relative_tolerance': '1e-10',
            'high_precision_saved_tolerance': '1e-55',
            'generic_numerical_derivative': 'Inaccurate diagnostic value is not a gate',
            'scope': 'Finite energies, majorant arithmetic and numerical profile constants'}


def check_kernel(saved, fresh, target):
    require(fresh['status'] == 'PASSED'
            and fresh['working_precision_decimal_digits'] >= 70,
            'Unexpected kernel verification status or precision')
    require(fresh['expectations_sha256'] == digest(target / 'KERNEL_EXPECTATIONS.md'),
            'Fresh kernel calculation used another expectations note')
    expected = {(i, number(v)) for i in (-7, -3, -1, 0, 1, 2, 5)
                for v in ('0.1', '1', '3')}
    rows = fresh['fourier_coefficient_checks']
    require(len(rows) == 21 and {(r['index'], number(r['v'])) for r in rows} == expected,
            'Unexpected Fourier-coefficient coverage')
    for row in rows:
        require(0 <= number(row['residual']) < number('1e-55'),
                'Kernel Fourier coefficient failed')
    new = {r['r']: r for r in fresh['individual_B_checks']}
    old = {r['r']: r for r in saved['individual_B_checks']}
    require(len(fresh['individual_B_checks']) == 4 and set(new) == {2, 5, 11, 25}
            and set(old) == set(new), 'Unexpected individual-B coverage')
    for r, row in new.items():
        require(row['D'] == 10 and number(row['Y']) == number(r)-number('0.5'),
                'Wrong individual-B parameters')
        close(row['B_direct'], row['B_laplace'], 'Laplace/digamma comparison')
        for field in ('B_direct', 'B_laplace'):
            close(row[field], old[r][field], 'Saved individual B')
        require(0 <= number(row['residual']) < number('1e-55'),
                'Large individual-B residual')
    item = fresh['counting_counterexample']
    expected_values = {'D': 7, 'T': 7, 'a1': 301, 'a2': 501, 'b1': 3, 'b2': 5,
                       'h': 2, 'actual_count_at_least': 1}
    require(all(item[key] == value for key, value in expected_values.items()),
            'Counting counterexample parameters changed')
    a1, a2, b1, b2 = (item[key] for key in ('a1', 'a2', 'b1', 'b2'))
    require(all(n % 2 for n in (a1, a2, b1, b2))
            and math.gcd(a1, b1) == math.gcd(a2, b2) == math.gcd(a1, a2) == 1,
            'Counterexample fractions are not reduced and odd')
    require(a1*b2-a2*b1 == item['h'] and max(b1, b2) < item['D'],
            'Counterexample determinant or denominators failed')
    require(Fraction(item['claimed_upper_bound']) == Fraction(item['D'], max(a1, a2))
            < item['actual_count_at_least'], 'Claimed counting bound was not contradicted')
    # pi < 22/7 proves this strict close-frequency test without floating rounding.
    require(0 < item['h'] < Fraction(28*b1*b2, 22*item['T']),
            'Counterexample does not satisfy the close-frequency restriction')
    require(item['close_frequency_condition'] is True
            and item['both_reduced_frequency_amplitudes_nonzero'] is True
            and item['status'] == 'COUNTEREXAMPLE_CONFIRMED',
            'Counterexample report status changed')
    return {'fourier_coefficients': 21, 'individual_B_cutoffs': [2, 5, 11, 25],
            'absolute_tolerance': '1e-55', 'counting_counterexample': 'CONFIRMED',
            'expectations_sha256': digest(target / 'KERNEL_EXPECTATIONS.md'),
            'scope': 'Finite kernel integrals and an exact counting counterexample'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_variance_scale')
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    if (ROOT / 'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True, exist_ok=True)
    report = {'started_utc': datetime.now(timezone.utc).isoformat(),
              'grh_proved': False, 'new_lean_theorems_verified': False,
              'analytical_theorems_verified': False,
              'scope': 'Package integrity and named finite numerical controls only',
              'checks': []}
    try:
        report['package'] = check_manifest()
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_calculations'] = 'not_run'
        else:
            work = output / 'work'
            require(not work.exists(), 'Use a fresh output directory; prior calculations are preserved')
            target = work / PACKAGE
            shutil.copytree(ROOT / PACKAGE, target,
                            ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            environment = os.environ.copy()
            environment['PYTHONDONTWRITEBYTECODE'] = '1'
            for script, filename in PROGRAMS:
                fresh_path = target / filename
                fresh_path.unlink()
                log = output / (Path(script).stem + '.log')
                with log.open('w', encoding='utf-8') as stream:
                    result = subprocess.run([sys.executable, str(target / script)], cwd=target,
                        env=environment, stdout=stream, stderr=subprocess.STDOUT,
                        timeout=300, check=False)
                require(result.returncode == 0, 'Calculation failed; inspect ' + str(log))
                require(fresh_path.is_file(), 'Calculation did not produce a fresh report')
                saved = json.loads((ROOT / PACKAGE / filename).read_text(encoding='utf-8'))
                fresh = json.loads(fresh_path.read_text(encoding='utf-8'))
                validator = check_numeric if filename == 'first_answer_numeric_checks.json' else check_kernel
                details = validator(saved, fresh, target)
                report['checks'].append({'script': PACKAGE + '/' + script,
                    'script_sha256': digest(target / script), 'status': 'PASSED',
                    'fresh_report': fresh_path.relative_to(ROOT).as_posix(), **details})
                print('PASSED', script, flush=True)
            check_manifest()
            report['status'] = 'PASSED'
    except Exception as error:
        report['status'] = 'FAILED'
        report['error'] = str(error)
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output / 'status.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)
    return 1 if report['status'] == 'FAILED' else 0


if __name__ == '__main__':
    raise SystemExit(main())
