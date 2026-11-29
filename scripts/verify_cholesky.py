#!/usr/bin/env python3
"""Check audit-package integrity and reproduce finite Cholesky diagnostics.

Calculations run on isolated copies. Passing this runner verifies the named
finite identities and numerical comparisons, not the analytical tail theorem,
an infinite-scale upper bound, or a new Lean theorem.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from datetime import datetime, timezone
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
CHOLESKY = 'continuation/2026-11-29_cholesky_audit'
FOLLOWUP = 'continuation/2026-11-29_followup_answers_audit'
DEPENDENCY = 'continuation/2026-11-29_multiview_audit/witness_norms_10000.csv'
PROGRAMS = [
    (CHOLESKY, 'check_cholesky_tail.py', 'cholesky_tail_checks.json'),
    (CHOLESKY, 'check_fourier_sieve.py', 'fourier_sieve_checks.json'),
    (CHOLESKY, 'check_two_conditions.py', 'two_conditions_checks.json'),
    (CHOLESKY, 'root_numeric_checks.py', 'root_numeric_checks.json'),
    (FOLLOWUP, 'check_kernel_diagonal.py', 'kernel_diagonal_checks.json'),
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def number(value) -> Decimal:
    result = Decimal(str(value))
    if not result.is_finite():
        raise ValueError('Nonfinite numerical result')
    return result


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(left, right, tolerance, label):
    error = abs(number(left) - number(right))
    require(error <= Decimal(tolerance), label + ': comparison failed')
    return error


def records(rows, cutoffs):
    result = {row['D']: row for row in rows}
    require(len(result) == len(rows) and set(result) == set(cutoffs),
            'Unexpected or duplicated cutoff set')
    return result


def check_manifests():
    receipts = []
    for name in (CHOLESKY, FOLLOWUP):
        directory = ROOT / name
        checked = set()
        for line in (directory / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
            expected, relative = line.split('  ', 1)
            path = (directory / relative).resolve()
            require(directory.resolve() in path.parents, 'Manifest path escaped package')
            require(relative not in checked, 'Duplicate manifest entry')
            require(digest(path) == expected, 'SHA-256 mismatch: ' + name + '/' + relative)
            checked.add(relative)
        actual = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
                  if p.is_file() and p.name != 'SHA256SUMS.txt'
                  and '__pycache__' not in p.parts}
        require(actual == checked, 'Incomplete package manifest: ' + name)
        receipts.append({'package': name, 'files': len(checked), 'status': 'PASSED'})
    for directory, script, report in PROGRAMS:
        require((ROOT / directory / script).is_file(), 'Missing verification script')
        json.loads((ROOT / directory / report).read_text(encoding='utf-8'))
    dependency_hash = digest(ROOT / DEPENDENCY)
    stored_kernel = json.loads((ROOT / FOLLOWUP / 'kernel_diagonal_checks.json').read_text())
    require(stored_kernel['source_csv_sha256'] == dependency_hash,
            'Stored kernel diagnostics refer to another witness CSV')
    return receipts, dependency_hash


def compare_rows(saved, fresh, cutoffs, keys, tolerance):
    old, new = records(saved, cutoffs), records(fresh, cutoffs)
    maximum = Decimal(0)
    for D in cutoffs:
        for key in keys:
            maximum = max(maximum, close(old[D][key], new[D][key], tolerance,
                                         f'D={D}, {key}'))
    return new, str(maximum)


def rational_interval(item):
    lo, hi = Fraction(item['lower_rational']), Fraction(item['upper_rational'])
    require(lo <= hi, 'Reversed Arb interval')
    require(hi - lo < Fraction(1, 10**45), 'Arb interval is unexpectedly wide')
    return lo, hi


def overlap(left, right):
    a, b = rational_interval(left), rational_interval(right)
    require(max(a[0], b[0]) <= min(a[1], b[1]), 'Disjoint Arb intervals')


def check_report(filename, saved, fresh, work):
    if filename == 'cholesky_tail_checks.json':
        rows, maximum = compare_rows(saved, fresh, (2, 4, 6, 10),
            ('J', 'B1_squared', 'coefficient_tail', 'physical_tail',
             'square_of_local_mean'), '1e-55')
        for row in rows.values():
            for key in ('exact_identity_residual', 'boundary_formula_residual',
                        'first_moment_residual'):
                close(row[key], 0, '1e-55', key)
            require(number(row['coefficient_tail']) >= 0, 'Negative coefficient tail')
            require(number(row['physical_tail']) >= number(row['coefficient_tail']),
                    'Physical tail is smaller than its variance')
            require(0 <= number(row['max_Lemma31_remainder_bound_ratio']) <= 1,
                    'Finite remainder check failed')
        return {'cutoffs': list(rows), 'max_saved_difference': maximum,
                'absolute_tolerance': '1e-55'}

    if filename == 'fourier_sieve_checks.json':
        require(fresh['amplitude_tests'] == 63, 'Unexpected amplitude-test coverage')
        close(fresh['max_amplitude_error'], 0, '1e-55', 'Grouped amplitudes')
        rows, maximum = compare_rows(saved['energies'], fresh['energies'],
            (2, 3, 5, 8, 10), ('E_direct', 'E_grouped', 'claimed_upper'), '1e-50')
        for row in rows.values():
            close(row['abs_error'], 0, '1e-54', 'Period energy')
            require(0 <= number(row['E_direct']) <= number(row['claimed_upper']),
                    'Finite mean-energy bound failed')
        return {'amplitudes': 63, 'energy_cutoffs': list(rows),
                'max_saved_difference': maximum, 'absolute_tolerance': '1e-50'}

    if filename == 'two_conditions_checks.json':
        rows, maximum = compare_rows(saved['rows'], fresh['rows'],
            (10, 20, 50, 100, 200, 400, 1000, 10000),
            ('B1_squared', 'B_boundary', 'q_squared', 'cross_term', 'I1',
             'q_variance', 'centered_constant_contribution', 'core_error',
             'projection_smallcell_error'), '1e-22')
        for row in rows.values():
            close(row['I1'], number(row['q_squared']) + number(row['cross_term'])
                  + number(row['actual_constant_contribution']), '1e-22', 'I1 expansion')
            close(row['I1'], number(row['q_variance'])
                  + number(row['centered_constant_contribution']), '1e-22', 'I1 centering')
            close(row['core_error'], number(row['I1'])
                  + (number(row['B1_squared']).sqrt() - 1)**2
                  - number(row['projection_smallcell_error']), '1e-22', 'Haar projection')
        return {'cutoffs': list(rows), 'max_saved_difference': maximum,
                'absolute_tolerance': '1e-22',
                'script_identity_assertions': '50-digit mpmath tolerances'}

    if filename == 'root_numeric_checks.json':
        require(fresh['rigorous_intervals'] is False, 'Incorrect diagnostic status')
        rows, maximum = compare_rows(saved['records'], fresh['records'],
            (10, 20, 50, 100, 200, 400),
            ('J', 'B1_squared', 'I1', 'I2', 'coordinate_tail_r_ge_R0',
             'physical_tail_x_le_1_over_R0_minus_1', 'boundary_mean_squared'), '1e-10')
        for row in rows.values():
            for key in ('tail_identity_error', 'core_identity_max_error', 'B1_A_error'):
                close(row[key], 0, '1e-11', key)
            close(row['J'], sum(number(row[key]) for key in
                  ('B1_squared', 'I1', 'I2', 'coordinate_tail_r_ge_R0')),
                  '1e-10', 'Complete finite decomposition')
        return {'cutoffs': list(rows), 'max_saved_difference': maximum,
                'absolute_tolerance': '1e-10',
                'full_J_source': 'Existing diagnostic witness CSV'}

    if filename == 'kernel_diagonal_checks.json':
        rows, maximum = compare_rows(saved['rows'], fresh['rows'],
            (10, 30, 100, 300, 1000, 3000, 10000),
            ('diagonal_approx', 'leading_log_over_3pi',
             'signed_ordered_offdiagonal_diagnostic'), '1e-12')
        old = records(saved['rows'], tuple(rows))
        for D, row in rows.items():
            overlap(old[D]['diagonal_arb'], row['diagonal_arb'])
            require(number(row['diagonal_approx']) > number(row['leading_log_over_3pi']),
                    'Finite diagonal lower-bound check failed')
        checks = fresh['individual_kernel_checks']
        require([(row['m'], row['n']) for row in checks] ==
                [(1, 1), (1, 2), (2, 3), (3, 5), (6, 10), (5, 7), (5, 5)],
                'Unexpected individual-kernel coverage')
        for row in checks:
            overlap(row['digamma'], row['cotangent'])
            require(row['intervals_overlap'] is True, 'Kernel interval check failed')
        require(fresh['source_csv_sha256'] == digest(work / DEPENDENCY),
                'Fresh kernel dependency hash mismatch')
        require(fresh['expected_formulas_note_sha256'] ==
                digest(work / FOLLOWUP / 'K_DIAGONAL_EXPECTATIONS.md'),
                'Fresh kernel expectation-note hash mismatch')
        return {'diagonal_cutoffs': list(rows), 'individual_kernel_pairs': len(checks),
                'max_saved_difference': maximum, 'absolute_tolerance': '1e-12',
                'scope': 'Arb diagonals/pairs; stored-J off-diagonals remain diagnostic'}
    raise ValueError('Unknown numerical report: ' + filename)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_cholesky')
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    if (ROOT / 'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True, exist_ok=True)
    report = {'started_utc': datetime.now(timezone.utc).isoformat(),
              'grh_proved': False, 'new_lean_theorems_verified': False,
              'scope': 'Package integrity, finite identities and numerical comparisons only',
              'checks': []}
    try:
        report['packages'], report['witness_csv_sha256'] = check_manifests()
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_calculations'] = 'not_run'
        else:
            work = output / 'work'
            require(not work.exists(), 'Use a fresh output directory; prior calculations are preserved')
            for package in (CHOLESKY, FOLLOWUP):
                shutil.copytree(ROOT / package, work / package,
                                ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            (work / DEPENDENCY).parent.mkdir(parents=True)
            shutil.copy2(ROOT / DEPENDENCY, work / DEPENDENCY)
            environment = os.environ.copy()
            environment['PYTHONDONTWRITEBYTECODE'] = '1'
            for package, script, filename in PROGRAMS:
                log = output / (Path(script).stem + '.log')
                target = work / package
                fresh_path = target / filename
                fresh_path.unlink()
                with log.open('w', encoding='utf-8') as stream:
                    result = subprocess.run([sys.executable, str(target / script)],
                        cwd=target, env=environment, stdout=stream,
                        stderr=subprocess.STDOUT, timeout=300, check=False)
                require(result.returncode == 0, 'Calculation failed; inspect ' + str(log))
                saved = json.loads((ROOT / package / filename).read_text(encoding='utf-8'))
                fresh = json.loads(fresh_path.read_text(encoding='utf-8'))
                detail = check_report(filename, saved, fresh, work)
                report['checks'].append({'script': package + '/' + script,
                    'script_sha256': digest(target / script), 'status': 'PASSED',
                    'fresh_report': (target / filename).relative_to(ROOT).as_posix(), **detail})
                print('PASSED', script, flush=True)
            report['status'] = 'PASSED'
    except Exception as error:
        report['status'] = 'FAILED'
        report['error'] = str(error)
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output / 'status.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)
    return 1 if report['status'] == 'FAILED' else 0


if __name__ == '__main__':
    raise SystemExit(main())
