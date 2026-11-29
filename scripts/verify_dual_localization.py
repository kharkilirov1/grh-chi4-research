#!/usr/bin/env python3
"""Check the dual-localization package and reproduce its named finite controls.

The analytic localization bound, its proof, and any infinite bounded-subsequence
claim are outside this runner's scope. Source-only mode uses the standard library.
Full mode deletes copied output reports before executing isolated copies of the
three programs. Imported witness data are integrity-checked, not recomputed here.
"""
from __future__ import annotations

import argparse
import csv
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
PACKAGE = 'continuation/2026-11-29_dual_localization_audit'
CSV_RELATIVE = 'continuation/2026-11-29_multiview_audit/witness_norms_10000.csv'
CSV_SHA256 = '378cf37715f2ac12f2e74f8ecf380766e6e4c51d58109e3c745111ea5584bfe7'
PROGRAMS = (
    ('duality', 'check_duality.py', 'duality_checks.json', 'EXPECTATIONS.md'),
    ('constants', 'check_second_constants.py', 'constant_audit_results.json', 'EXPECTATIONS.md'),
    ('geometry', 'check_second_geometry.py', 'second_geometry_checks.json', 'GEOMETRY_EXPECTATIONS.md'),
)
getcontext().prec = 100


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def number(value):
    result = Decimal(str(value))
    require(result.is_finite(), 'Nonfinite numerical value')
    return result


def close(left, right, label, absolute='1e-55', relative='0'):
    left, right = number(left), number(right)
    difference = abs(left-right)
    limit = number(absolute) + number(relative)*max(abs(left), abs(right))
    require(difference <= limit, 'Numerical comparison failed: ' + label)
    return difference


def floating(left, right, label):
    return close(left, right, label, absolute='1e-11', relative='1e-11')


def records(rows, keys, expected, label):
    keys = (keys,) if isinstance(keys, str) else keys
    indexed = {tuple(row[key] for key in keys): row for row in rows}
    expected = {(key,) for key in expected} if len(keys) == 1 else set(expected)
    require(len(indexed) == len(rows) and set(indexed) == expected,
            'Unexpected or duplicated coverage: ' + label)
    return indexed


def read_json(path):
    def unique_pairs(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, 'Duplicate JSON key: ' + key)
            result[key] = value
        return result
    return json.loads(Path(path).read_text(encoding='utf-8'), object_pairs_hook=unique_pairs)


def check_manifest():
    directory = ROOT / PACKAGE
    manifest = directory / 'SHA256SUMS.txt'
    checked = set()
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected, relative = line.split('  ', 1)
        name = PurePosixPath(relative)
        require(re.fullmatch('[0-9a-f]{64}', expected) is not None, 'Malformed manifest hash')
        require(not name.is_absolute() and '..' not in name.parts and '\\' not in relative,
                'Invalid manifest path')
        path = (directory / relative).resolve()
        require(directory.resolve() in path.parents, 'Manifest path escaped package')
        require(relative not in checked and relative != 'SHA256SUMS.txt',
                'Duplicate or self-referential manifest path')
        require(path.is_file() and digest(path) == expected, 'SHA-256 mismatch: ' + relative)
        checked.add(relative)
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
              if p.is_file() and p != manifest and '__pycache__' not in p.parts}
    require(bool(checked) and actual == checked, 'Package manifest does not cover every file')
    for subdir, script, output, expectations in PROGRAMS:
        for filename in (script, output, expectations):
            require(subdir+'/'+filename in checked, 'Missing finite-control source: '+filename)
        read_json(directory/subdir/output)
    return {'package': PACKAGE, 'files': len(checked), 'status': 'PASSED',
            'manifest_sha256': digest(manifest)}


def check_csv(path):
    require(path.is_file() and digest(path) == CSV_SHA256, 'Witness CSV SHA-256 mismatch')
    with path.open(newline='', encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream))
    by_D = {int(row['D']): row for row in rows}
    require(len(rows) == len(by_D) == 9999 and set(by_D) == set(range(2, 10001)),
            'Witness CSV has missing, duplicate, or extra cutoffs')
    for row in rows:
        require(number(row['A']) > 0 and number(row['J']) > 0, 'Invalid witness CSV energy')
    return by_D


def check_duality(saved, fresh, target, csv_rows):
    require(fresh['status'] == 'all preregistered finite checks passed'
            and fresh['precision_digits'] == 80 and number(fresh['tolerance']) == number('1e-60'),
            'Unexpected duality status, precision, or internal tolerance')
    odd = (1, 3, 5, 7, 9, 11)
    new = records(fresh['periodic_gram_exact'], ('m', 'n'),
                  {(m, n) for m in odd for n in odd}, 'exact periodic Gram')
    old = records(saved['periodic_gram_exact'], ('m', 'n'), set(new), 'saved exact Gram')
    for (m, n), row in new.items():
        character = 1 if (m*n) % 4 == 1 else -1
        expected = Fraction(character*math.gcd(m, n)**2, m*n)
        require(Fraction(row['value']) == Fraction(old[(m, n)]['value']) == expected
                and row['exact_equal'] is True, 'Exact periodic Gram equality failed')
    groups = (
        ('dilation_norm', 'D', (2, 3, 5, 10), ('original_J', 'swapped_J')),
        ('periodic_A_mean', 'D', (10, 30, 100), ('cells', 'gcd_form')),
        ('exact_remainder', 'r', (2, 5, 11, 25), ('B', 'centered_tail_integral', 'exact_remainder_rhs')),
    )
    for group, key, cutoffs, fields in groups:
        new = records(fresh[group], key, cutoffs, group)
        old = records(saved[group], key, cutoffs, 'saved '+group)
        for index, row in new.items():
            for field in fields:
                close(row[field], old[index][field], group+' saved '+field, absolute='1e-40')
            require(0 <= number(row['abs_error']) < number('1e-60'),
                    'Large reported duality residual')
            close(row[fields[0]], row[fields[-1]], group+' independent routes', absolute='1e-40')
            if group == 'exact_remainder':
                require(row['D'] == 10, 'Wrong exact-remainder cutoff')
            elif group == 'dilation_norm':
                require(number(row['original_J']) > 0, 'Nonpositive norm')
                close(row['original_J'], csv_rows[row['D']]['J'], 'Independent norm vs stored CSV',
                      absolute='1e-14')
    return {'exact_rational_gram_pairs': 36, 'dilation_cutoffs': [2, 3, 5, 10],
            'periodic_mean_cutoffs': [10, 30, 100], 'remainder_r': [2, 5, 11, 25],
            'reported_residual_ceiling': '1e-60', 'serialized_value_tolerance': '1e-40',
            'scope': 'Finite exact rational Gram identities and high-precision numerical controls'}


def check_constants(saved, fresh, target, csv_rows):
    require(fresh['status'] == 'PASS', 'Constant controls failed')
    require(fresh['sha256'] == {
        'EXPECTATIONS.md': digest(target/'EXPECTATIONS.md'),
        'check_second_constants.py': digest(target/'check_second_constants.py')},
        'Constant report source hashes changed')
    require(fresh['theorem_domain'] == 'integer D >= ceil(exp(10)) = 22027',
            'Unexpected statement domain label')
    groups = (
        ('periodic_gram', 'D', (10, 30, 100),
         ('gcd_sum_binary64', 'rational_jump_integral_binary64'),
         ('gcd_sum_decimal70', 'rational_jump_integral_decimal70')),
        ('low_frequency_energy', 'N', (10, 100, 400),
         ('double_kernel_binary64', 'step_integral_plus_boundary_binary64'),
         ('double_kernel_decimal70', 'step_integral_plus_boundary_decimal70')),
    )
    for group, key, cutoffs, float_fields, precise_fields in groups:
        new = records(fresh[group], key, cutoffs, group)
        old = records(saved[group], key, cutoffs, 'saved '+group)
        for index, row in new.items():
            require(row['passed'] is True, 'Finite constant identity did not pass')
            for field in float_fields:
                floating(row[field], old[index][field], group+' saved '+field)
                floating(row[field], row['supplied_value'], group+' supplied value')
            for field in precise_fields:
                close(row[field], old[index][field], group+' saved '+field)
            floating(row[float_fields[0]], row[float_fields[1]], group+' binary routes')
            close(row[precise_fields[0]], row[precise_fields[1]], group+' Decimal routes')
            floating(row[float_fields[0]], row[precise_fields[0]], group+' precision comparison')
            for residual, ceiling in (('absolute_route_difference_binary64', '1e-10'),
                                      ('absolute_route_difference_decimal70', '1e-55')):
                require(0 <= number(row[residual]) < number(ceiling), 'Large constant-control residual')
            if group == 'periodic_gram':
                require(row['jump_intervals_on_0_1'] == {10: 7, 30: 70, 100: 854}[row['D']],
                        'Wrong rational-cell coverage')
            else:
                require(number(row['boundary_binary64']) >= 0, 'Negative boundary square')
                floating(row['boundary_binary64'], old[index]['boundary_binary64'], 'Saved boundary')

    new = records(fresh['component_diagnostics'], 'T', (10.0, 10.1, 12.0, 20.0, 50.0, 100.0),
                  'component diagnostics')
    old = records(saved['component_diagnostics'], 'T', [key[0] for key in new], 'saved components')
    for index, row in new.items():
        T = row['T']
        require(row['N'] == math.floor(T*T), 'Incorrect frequency split')
        expected = {
            'delta': math.sqrt(math.log(T))/(T*T), 'harmonic_norm_bound': 1,
            'low_frequency_squared_bound': 18*row['N']/(T*T),
            'high_frequency_squared_bound_as_supplied': (160/9)*(1+math.pi**2*math.log(T)/(96*T**4)),
            'remainder_squared_bound': 24*T*T/(math.exp(T)*math.log(T))+3/(math.exp(T)*T*T),
        }
        expected['triangle_squared_bound_using_these_values'] = (
            1+math.sqrt(expected['low_frequency_squared_bound'])
            +math.sqrt(expected['high_frequency_squared_bound_as_supplied'])
            +math.sqrt(expected['remainder_squared_bound']))**2
        for field, value in expected.items():
            floating(row[field], value, 'Component formula '+field)
            floating(row[field], old[index][field], 'Saved component '+field)
        require(0 <= number(row['low_frequency_squared_bound']) <= 18
                and 0 <= number(row['high_frequency_squared_bound_as_supplied']) < 18
                and 0 <= number(row['remainder_squared_bound']) < number('0.25')
                and number(row['triangle_squared_bound_using_these_values']) < 100
                and row['passed'] is True, 'Finite component bound failed')

    e10 = sum((Fraction(10**k, math.factorial(k)) for k in range(15)), Fraction())
    e2 = sum((Fraction(2**k, math.factorial(k)) for k in range(8)), Fraction())
    e2 += Fraction(2**8, math.factorial(8))/(1-Fraction(2, 9))
    expected = {
        'e10_positive_Taylor_lower_gt_10000': (e10, '>', Fraction(10000)),
        'e2_Taylor_plus_geometric_upper_lt_10': (e2, '<', Fraction(10)),
        'high_frequency_uniform_constant_lt_18': (Fraction(160, 9)*(1+Fraction(1, 9600)), '<', Fraction(18)),
        'remainder_uniform_constant_lt_one_quarter': (Fraction(12, 100)+Fraction(3, 1000000), '<', Fraction(1, 4)),
        'sqrt18_lt_17_over_4': (Fraction(18), '<', Fraction(17, 4)**2),
    }
    new = records(fresh['exact_rational_certificates'], 'name', expected, 'rational certificates')
    old = records(saved['exact_rational_certificates'], 'name', expected, 'saved rational certificates')
    for (name,), row in new.items():
        left, relation, right = expected[name]
        require((Fraction(row['left_exact']), row['relation'], Fraction(row['right_exact']))
                == (left, relation, right), 'Rational certificate endpoints changed')
        require((left > right if relation == '>' else left < right)
                and row['passed'] is True, 'False rational certificate')
        prior = old[(name,)]
        require(Fraction(prior['left_exact']) == left and Fraction(prior['right_exact']) == right
                and prior['relation'] == relation, 'Saved rational endpoints changed')
        floating(row['left_float'], float(left), 'Rational left display')
        floating(row['right_float'], float(right), 'Rational right display')
    require(1+2*Fraction(17, 4)+Fraction(1, 2) == 10, 'Triangle endpoint arithmetic failed')
    return {'periodic_cutoffs': [10, 30, 100], 'low_frequency_cutoffs': [10, 100, 400],
            'component_samples': 6, 'exact_rational_certificates': 5,
            'high_precision_tolerance': '1e-55',
            'scope': 'Finite identities and exact endpoint arithmetic; the analytic theorem is not machine-verified'}


def interval(value, label):
    require(isinstance(value['arb'], str) and value['arb'], 'Missing Arb display: '+label)
    lower, upper = Fraction(value['lower_rational']), Fraction(value['upper_rational'])
    require(lower <= upper and upper-lower < Fraction(1, 10**60),
            'Invalid or too-wide rational Arb enclosure: '+label)
    return lower, upper


def overlap(left, right, label):
    require(max(left[0], right[0]) <= min(left[1], right[1]), 'Disjoint intervals: '+label)


def checked_interval(new, old, label):
    result = interval(new, label)
    overlap(result, interval(old, 'saved '+label), 'fresh/saved '+label)
    return result


def check_geometry(saved, fresh, target, csv_rows):
    require(fresh['precision_bits'] == 256, 'Unexpected Arb precision')
    require(fresh['expectations_sha256'] == digest(target/'GEOMETRY_EXPECTATIONS.md'),
            'Geometry expectations hash changed')
    pairs = {}
    for field in ('digamma', 'closed_form'):
        pairs[field] = checked_interval(fresh['K_1_3'][field], saved['K_1_3'][field], 'K13 '+field)
        require(0 < pairs[field][0] <= pairs[field][1] < Fraction(1, 10), 'Invalid K13 interval')
    overlap(*pairs.values(), 'K13 independent routes')
    small, prior = fresh['D_real_3_through_5'], saved['D_real_3_through_5']
    values = {field: checked_interval(small[field], prior[field], field)
              for field in ('w_at_5', 'threshold', 'strict_gap_at_5')}
    require(0 < values['w_at_5'][0] and values['w_at_5'][1] < values['threshold'][0]
            and values['strict_gap_at_5'][0] > 0, 'Small-D geometric inequality failed')
    overlap(values['strict_gap_at_5'],
            (values['threshold'][0]-values['w_at_5'][1], values['threshold'][1]-values['w_at_5'][0]),
            'Small-D gap identity')

    jump, prior = fresh['jump_at_11'], saved['jump_at_11']
    require(jump['strict_rational_claim'] == '6938/1000000 < jump < 6939/1000000'
            and jump['claim_certified_by_both_routes'] is True, 'Unexpected jump claim')
    values = {field: checked_interval(jump[field], prior[field], 'jump '+field)
              for field in ('cotangent', 'direct_digamma')}
    for lower, upper in values.values():
        require(Fraction(6938, 1000000) < lower <= upper < Fraction(6939, 1000000),
                'Rational jump certificate failed')
    overlap(*values.values(), 'Jump independent routes')
    new = records(jump['kernel_pair_checks'], ('m', 'n'), {(m, 11) for m in (1, 3, 5, 7)}, 'jump kernels')
    old = records(prior['kernel_pair_checks'], ('m', 'n'), set(new), 'saved jump kernels')
    for key, row in new.items():
        left = checked_interval(row['cotangent'], old[key]['cotangent'], 'cotangent kernel')
        right = checked_interval(row['direct_digamma'], old[key]['direct_digamma'], 'digamma kernel')
        overlap(left, right, 'Kernel routes')
        require(left[0] > 0 and right[0] > 0 and row['overlap'] is True, 'Invalid positive kernel')

    coherent, prior = fresh['coherent_frequency_example'], saved['coherent_frequency_example']
    period = checked_interval(coherent['generic_period_upper_constant'], prior['generic_period_upper_constant'],
                              'generic period constant')
    local = checked_interval(coherent['local_energy_lower_constant'], prior['local_energy_lower_constant'],
                             'local lower constant')
    require(0 < period[0] <= period[1] < 1 and 0 < local[0] <= local[1] < 1,
            'Coherent-frequency constants failed')
    new = records(coherent['finite_normalization_checks'], 'D', (8, 9, 10, 11, 32, 100, 400), 'coherent examples')
    old = records(prior['finite_normalization_checks'], 'D', [key[0] for key in new], 'saved coherent examples')
    for (D,), row in new.items():
        count = sum(k % 2 for k in range((3*D+1)//2, 2*D+1))
        require(row['odd_count'] == count == (D+2)//4 and 8*count >= D, 'Wrong odd-frequency count')
        energy = checked_interval(row['period_energy'], old[(D,)]['period_energy'], 'coherent period energy')
        normalized = checked_interval(row['period_energy_times_D_logD_squared'],
            old[(D,)]['period_energy_times_D_logD_squared'], 'coherent normalized energy')
        require(energy[0] > 0 and 0 < normalized[0] <= normalized[1] < 1, 'Coherent energy bound failed')
        midpoint = number((energy[0]+energy[1]).numerator)/number((energy[0]+energy[1]).denominator)/2
        norm_mid = number((normalized[0]+normalized[1]).numerator)/number((normalized[0]+normalized[1]).denominator)/2
        close(norm_mid, midpoint*D*number(D).ln()**2, 'Coherent normalization arithmetic')

    new = records(fresh['balance_identity_checks'], 'D', ('7.5', '10', '11', '20', '30'), 'balance identity')
    old = records(saved['balance_identity_checks'], 'D', [key[0] for key in new], 'saved balance identity')
    for key, row in new.items():
        values = {field: checked_interval(row[field], old[key][field], 'balance '+field)
                  for field in ('direct_Q_star', 'smooth_part', 'jump_part', 'residual')}
        direct, smooth, jumps, residual = (values[field] for field in
            ('direct_Q_star', 'smooth_part', 'jump_part', 'residual'))
        computed = (direct[0]-smooth[1]-jumps[1], direct[1]-smooth[0]-jumps[0])
        require(computed[0] <= 0 <= computed[1] and residual[0] <= 0 <= residual[1]
                and row['residual_contains_zero'] is True, 'Balance residual excludes zero')
        overlap(computed, residual, 'Balance residual consistency')

    witness, prior = fresh['stored_witness_diagnostics'], saved['stored_witness_diagnostics']
    require(witness['source_csv_sha256'] == prior['source_csv_sha256'] == CSV_SHA256
            and witness['source_csv_name'] == 'witness_norms_10000.csv' and witness['rows'] == 9999,
            'Wrong imported witness provenance')
    ranges = ((2, 200), (4, 200), (2, 10000), (4, 10000))
    new = records(witness['range_summaries'], ('D_from', 'D_through'), ranges, 'CSV range summaries')
    old = records(prior['range_summaries'], ('D_from', 'D_through'), ranges, 'saved CSV summaries')
    for (lower, upper), row in new.items():
        values = [(D, number(csv_rows[D]['J'])-number(csv_rows[D]['A'])) for D in range(lower, upper+1)]
        positives = [(D, value) for D, value in values if value > 0]
        require(row['number_rows'] == len(values) and not positives and row['positive_J_minus_A'] == [],
                'Unexpected positive finite CSV gap or incomplete range')
        for field, expected in (('minimum', min(values, key=lambda item: item[1])),
                                ('maximum', max(values, key=lambda item: item[1]))):
            require(row[field]['D'] == expected[0] == old[(lower, upper)][field]['D'],
                    'Wrong finite witness extremizer')
            require(number(row[field]['J_minus_A']) == expected[1]
                    == number(old[(lower, upper)][field]['J_minus_A']), 'Wrong finite witness gap')
    selected = (2, 3, 4, 5, 10, 11, 100, 200, 1000, 10000)
    new = records(witness['selected_rows'], 'D', selected, 'CSV selected rows')
    old = records(prior['selected_rows'], 'D', selected, 'saved CSV selected rows')
    for (D,), row in new.items():
        for field in ('A', 'J'):
            require(number(row[field]) == number(csv_rows[D][field]) == number(old[(D,)][field]),
                    'Selected witness row changed')
        require(number(row['J_minus_A']) == number(row['J'])-number(row['A']), 'Wrong selected witness difference')
    return {'arb_precision_bits': 256, 'jump_at_11_rational_interval': ['6938/1000000', '6939/1000000'],
            'jump_kernel_pairs': 4, 'coherent_examples': 7, 'finite_balance_checks': 5,
            'arb_enclosure_width_ceiling': '1e-60', 'witness_csv_sha256': CSV_SHA256,
            'imported_witness_rows': 9999, 'imported_witness_recomputed': False,
            'scope': 'Fresh finite Arb enclosures and imported CSV diagnostics; no global geometric inequality is certified'}


VALIDATORS = {'duality': check_duality, 'constants': check_constants, 'geometry': check_geometry}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_dual_localization')
    args = parser.parse_args()
    output = (ROOT/args.output).resolve()
    if (ROOT/'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True, exist_ok=True)
    report = {'started_utc': datetime.now(timezone.utc).isoformat(),
              'grh_proved': False, 'new_lean_theorems_verified': False,
              'analytical_theorems_verified': False, 'infinite_uniform_bound_verified': False,
              'scope': 'Package integrity and named finite controls; imported CSV integrity only', 'checks': []}
    try:
        report['package'] = check_manifest()
        csv_rows = check_csv(ROOT/CSV_RELATIVE)
        report['input_csv'] = {'path': CSV_RELATIVE, 'sha256': CSV_SHA256, 'rows': len(csv_rows)}
        # Validate coverage and certificate endpoints even in source-only mode.
        for subdir, script, filename, expectations in PROGRAMS:
            saved = read_json(ROOT/PACKAGE/subdir/filename)
            VALIDATORS[subdir](saved, saved, ROOT/PACKAGE/subdir, csv_rows)
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_calculations'] = 'not_run'
        else:
            work = output/'work'
            require(not work.exists(), 'Use a fresh output directory; prior calculations are preserved')
            target = work/PACKAGE
            shutil.copytree(ROOT/PACKAGE, target, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            copied_csv = work/CSV_RELATIVE
            copied_csv.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT/CSV_RELATIVE, copied_csv)
            copied_rows = check_csv(copied_csv)
            environment = os.environ.copy()
            environment['PYTHONDONTWRITEBYTECODE'] = '1'
            for subdir, script, filename, expectations in PROGRAMS:
                location = target/subdir
                fresh_path = location/filename
                fresh_path.unlink()
                require(not fresh_path.exists(), 'Copied report was not removed')
                command = [sys.executable, str(location/script)]
                if subdir == 'geometry':
                    command += ['--csv', str(copied_csv)]
                log = output/(Path(script).stem+'.log')
                with log.open('w', encoding='utf-8') as stream:
                    result = subprocess.run(command, cwd=location, env=environment,
                        stdout=stream, stderr=subprocess.STDOUT, timeout=300, check=False)
                require(result.returncode == 0, 'Finite calculation failed; inspect '+str(log))
                require(fresh_path.is_file(), 'Calculation produced no fresh JSON report')
                saved = read_json(ROOT/PACKAGE/subdir/filename)
                fresh = read_json(fresh_path)
                details = VALIDATORS[subdir](saved, fresh, location, copied_rows)
                require(digest(location/script) == digest(ROOT/PACKAGE/subdir/script)
                        and digest(location/expectations) == digest(ROOT/PACKAGE/subdir/expectations),
                        'A finite program changed its copied source or expectations')
                report['checks'].append({'script': PACKAGE+'/'+subdir+'/'+script,
                    'script_sha256': digest(location/script), 'status': 'PASSED',
                    'fresh_report': fresh_path.relative_to(ROOT).as_posix(),
                    'fresh_report_sha256': digest(fresh_path), **details})
                print('PASSED', subdir+'/'+script, flush=True)
            check_manifest()
            check_csv(copied_csv)
            check_csv(ROOT/CSV_RELATIVE)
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
