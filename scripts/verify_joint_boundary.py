#!/usr/bin/env python3
"""Verify the joint-boundary package and reproduce its named finite controls.

Source-only mode uses the standard library. It verifies complete manifest
coverage, provenance, finite-case coverage, numerical consistency, and exact
Fraction endpoint certificates. Full mode removes the copied reports before
running all three programs in an isolated copy. Neither mode machine-verifies
the all-D analytic proof or the remaining bounded-subsequence research target.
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
PACKAGE = 'continuation/2026-11-29_joint_boundary_audit'
PROGRAMS = (
    ('boundary', 'check_boundary_constants.py', 'boundary_constants.json'),
    ('discrete', 'check_discrete_average.py', 'discrete_average_checks.json'),
    ('numeric', 'check_joint_boundary.py', 'joint_boundary_numeric_checks.json'),
)
BOUNDARY_CUTOFFS = (22027, 65536, 262144, 1048576)
BOUNDARY_REFERENCES = {
    22027: ('0.0341580799852', '0.000297591703873'),
    65536: ('0.0282956850429', '0.000229693583309'),
    262144: ('0.0209275914818', '0.000198213461026'),
    1048576: ('0.0173329109348', '0.000135046943468'),
}
NORM_REFERENCES = {
    5: ('0.856301201410154', '1.1114261e-6', '3.5967710e-6'),
    11: ('0.874598697422556', '1.1595638e-6', '8.7873230e-6'),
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


def close(left, right, label, absolute='1e-55', relative='0'):
    left, right = number(left), number(right)
    difference = abs(left-right)
    limit = number(absolute)+number(relative)*max(abs(left), abs(right))
    require(difference <= limit, 'Numerical comparison failed: '+label)
    return difference


def floating(left, right, label):
    return close(left, right, label, absolute='1e-11', relative='1e-11')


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
    return json.loads(Path(path).read_text(encoding='utf-8'),
                      object_pairs_hook=unique_pairs, parse_constant=reject_constant)


def check_manifest():
    directory = ROOT/PACKAGE
    manifest = directory/'SHA256SUMS.txt'
    checked = set()
    require(directory.is_dir() and manifest.is_file(), 'Missing joint-boundary package manifest')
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


def check_provenance(report, location, script):
    require(report['expectations_sha256'] == digest(location/'EXPECTATIONS.md')
            and report['script_sha256'] == digest(location/script),
            'Finite report source hashes do not match: '+script)


def lower_exp(x, degree):
    return sum((x**k/Fraction(math.factorial(k)) for k in range(degree+1)), Fraction())


def upper_exp(x, degree):
    ratio = x/Fraction(degree+2)
    require(0 <= ratio < 1, 'Invalid geometric-tail ratio')
    return lower_exp(x, degree)+x**(degree+1)/Fraction(math.factorial(degree+1))/(1-ratio)


def check_boundary(saved, fresh, location):
    require(fresh['status'] == 'PASSED_EXACT_RATIONAL_CONSTANTS'
            and fresh['polynomial_identity_verified'] is True,
            'Boundary constant certificate status failed')
    for flag in ('original_user_zip_verified', 'full_joint_energy_bounded_subsequence_proved',
                 'analytic_infinite_range_machine_verified'):
        require(fresh[flag] is False, 'Unexpected analytical or archive verification claim')
    check_provenance(fresh, location, 'check_boundary_constants.py')
    quotient = [4, 0, -4, 0, 5, -4, 1]
    product = [0]*9
    for j, coefficient in enumerate(quotient):
        product[j] += coefficient
        product[j+2] += coefficient
    product[0] -= 4
    require(product == [0, 0, 0, 0, 1, -4, 6, -4, 1],
            'Independent pi-bound polynomial identity failed')
    functional = Fraction(4, 3)*(3*(1+Fraction(22, 7)**2/4)+Fraction(512, 63))
    expected = {
        'exp2_upper_below_10': (upper_exp(Fraction(2), 7), '<', Fraction(10)),
        'exp12_over_5_lower_above_10': (lower_exp(Fraction(12, 5), 5), '>', Fraction(10)),
        'exp9_over_8_lower_above_3': (lower_exp(Fraction(9, 8), 4), '>', Fraction(3)),
        'exp10_lower_above_20000': (lower_exp(Fraction(10), 14), '>', Fraction(20000)),
        'pi_lower_integral_polynomial_above_3': (
            4*sum((Fraction((-1)**k, 2*k+1) for k in range(8)), Fraction()), '>', Fraction(3)),
        'pi_upper_integral_identity_rational_part': (
            sum((Fraction(v, j+1) for j, v in enumerate(quotient)), Fraction()), '=', Fraction(22, 7)),
        'pi_squared_upper_below_10': (Fraction(22, 7)**2, '<', Fraction(10)),
        'C_shift_majorant_below_5': (Fraction(4, 3)+Fraction(32, 9), '<', Fraction(5)),
        'harmonic_prime_strict_upper_endpoint': (2+8*Fraction(9, 8)/9, '=', Fraction(3)),
        'V_boundary_functional_below_25': (functional, '<', Fraction(25)),
        'V_functional_displayed_fraction': (functional, '=', Fraction(228872, 9261)),
        'delta10_squared_below_1_over_4096': (Fraction(12, 5)/10000, '<', Fraction(1, 4096)),
        'u10_squared_below_1_over_16': (10*Fraction(12, 5)/400, '<', Fraction(1, 16)),
        'v10_squared_below_one_quarter': (Fraction(3, 25)+Fraction(1, 400000), '<', Fraction(1, 4)),
        'normalized_boundary_norm_below_16': (15+Fraction(1, 4)+Fraction(1, 2), '<', Fraction(16)),
        'normalized_boundary_square_below_256': ((15+Fraction(1, 4)+Fraction(1, 2))**2, '<', Fraction(256)),
    }
    new = records(fresh['certificates'], 'name', expected, 'exact boundary certificates')
    old = records(saved['certificates'], 'name', expected, 'saved boundary certificates')
    for (name,), row in new.items():
        left, relation, right = expected[name]
        values = (Fraction(row['left_exact']), row['relation'], Fraction(row['right_exact']))
        prior = old[(name,)]
        require(values == expected[name] == (
            Fraction(prior['left_exact']), prior['relation'], Fraction(prior['right_exact'])),
            'Boundary certificate operands changed: '+name)
        holds = {'<': left < right, '>': left > right, '=': left == right}[relation]
        require(holds and row['passed'] is True, 'Exact rational inequality failed: '+name)
    return {'exact_rational_certificates': len(expected), 'polynomial_identity_checked': True,
            'scope': 'Finite exact arithmetic supports the separately written analytic proof'}


def decimal_atan(x):
    term, result, k = x, x, 1
    while True:
        term *= -x*x
        change = term/(2*k+1)
        result += change
        if abs(change) < Decimal('1e-105'):
            return result
        k += 1


# Used only for consistency checks of finite serialized numbers, not enclosures.
PI = 16*decimal_atan(Decimal(1)/5)-4*decimal_atan(Decimal(1)/239)
RHO = 3*(1-PI/4)


@lru_cache(None)
def mobius(n):
    value, sign, prime = n, 1, 2
    while prime*prime <= value:
        if value % prime == 0:
            value //= prime
            sign = -sign
            if value % prime == 0:
                return 0
        prime += 1
    return -sign if value > 1 else sign


def coefficient_l1(D):
    logarithm = number(D).ln()
    return sum((number(abs(mobius(n)))*(number(D)/n).ln()/logarithm
                for n in range(1, D+1, 2)), Decimal(0))


def high_precision_identity(row, fields, residual='absolute_difference'):
    difference = close(row[fields[0]], row[fields[1]], 'Independent high-precision routes',
                       absolute='1e-60')
    require(0 <= number(row[residual]) < number('1e-60'), 'Large reported high-precision residual')
    close(row[residual], difference, 'Residual agrees with serialized route values', absolute='1e-60')


def compare_fields(row, old, fields, label, binary=False):
    for field in fields:
        (floating if binary else close)(row[field], old[field], label+' saved '+field)


def check_discrete(saved, fresh, location):
    require(fresh['status'] == 'PASSED_FINITE_CONTROLS'
            and fresh['precision_decimal_digits'] == 80
            and number(fresh['tolerance']) == number('1e-60'), 'Discrete status or precision mismatch')
    require(fresh['original_user_zip_checked'] is False and fresh['infinite_uniform_bound_proved'] is False,
            'Unexpected discrete analytical or archive verification claim')
    check_provenance(fresh, location, 'check_discrete_average.py')
    close(fresh['rho'], RHO, 'Discrete tail constant')
    close(fresh['rho'], saved['rho'], 'Saved discrete tail constant')
    groups = (
        ('coordinate_identity', ('D', 'j'), {(D, j) for D in (2, 3, 5, 11) for j in (1, 2, 3, 4, 7, 12)},
         ('old_B', 'new_K')),
        ('half_integer_coefficients', ('D', 'j'), {(D, j) for D in (2, 5, 11) for j in (1, 2, 4, 7)},
         ('cell_coefficient', 'expected_coefficient')),
    )
    coordinate_rows = None
    for group, keys, cases, fields in groups:
        new = records(fresh[group], keys, cases, group)
        old = records(saved[group], keys, cases, 'saved '+group)
        for key, row in new.items():
            high_precision_identity(row, fields)
            compare_fields(row, old[key], fields, group)
            if group == 'half_integer_coefficients':
                close(row['expected_coefficient'], -4*number(coordinate_rows[key]['new_K'])/PI,
                      'Half-integer coefficient agrees with K coordinate')
        if group == 'coordinate_identity':
            coordinate_rows = new

    cases = {(D, N) for D in (2, 3, 5, 11) for N in {D, D*D, max(64, D*D)}}
    new = records(fresh['positive_tail_checks'], ('D', 'N'), cases, 'positive tails')
    old = records(saved['positive_tail_checks'], ('D', 'N'), cases, 'saved positive tails')
    full_norms = {}
    for (D, N), row in new.items():
        fields = ('J_full_period', 'partial_K_square_sum', 'remaining_energy', 'rho_LD_bound', 'explicit_D_bound')
        compare_fields(row, old[(D, N)], fields, 'positive tails')
        J, partial, tail, sharp, loose = (number(row[field]) for field in fields)
        require(J > 0 and partial > 0 and tail >= -number('1e-60')
                and tail <= sharp+number('1e-60') and 0 < sharp <= loose+number('1e-60')
                and row['passed'] is True, 'Positive tail inequality failed')
        close(tail, J-partial, 'Positive-tail arithmetic')
        logarithm = number(D).ln()
        close(sharp, RHO**2*coefficient_l1(D)**2/(N-1), 'Sharp tail bound formula')
        close(loose, RHO**2*(D-1+logarithm)**2/(4*logarithm**2*(N-1)), 'Explicit tail bound formula')
        if D in full_norms:
            close(J, full_norms[D], 'Full norm stable across truncations')
        full_norms[D] = J

    new = records(fresh['scale_average_checks'], 'endpoint_D', (5, 11, 12), 'scale averages')
    old = records(saved['scale_average_checks'], 'endpoint_D', (5, 11, 12), 'saved scale averages')
    for (D,), row in new.items():
        high_precision_identity(row, ('direct_piecewise_integral', 'explicit_pair_formula'))
        compare_fields(row, old[(D,)], ('B', 'direct_piecewise_integral', 'explicit_pair_formula',
                                      'diagonal', 'off_diagonal'), 'scale averages')
        close(row['B'], number(D).ln(), 'Scale endpoint logarithm')
        close(row['explicit_pair_formula'], number(row['diagonal'])+number(row['off_diagonal']),
              'Diagonal and off-diagonal sum')
        require(number(row['direct_piecewise_integral']) > 0 and number(row['diagonal']) > 0,
                'Nonpositive scale energy')

    new = records(fresh['diagonal_checks'], 'endpoint_D', (2, 5, 11, 100, 1000), 'diagonal bounds')
    old = records(saved['diagonal_checks'], 'endpoint_D', (2, 5, 11, 100, 1000), 'saved diagonal bounds')
    for (D,), row in new.items():
        compare_fields(row, old[(D,)], ('B', 'diagonal', 'main_B_over_4pi', 'error', 'bound_5pi_over_4'),
                       'diagonal bounds')
        B = number(D).ln()
        diagonal = PI/4*sum((number(mobius(n)**2)/n*(1-number(n).ln()/B)**3
                            for n in range(1, D+1, 2)), Decimal(0))
        close(row['B'], B, 'Diagonal endpoint logarithm')
        close(row['diagonal'], diagonal, 'Independently summed diagonal')
        close(row['main_B_over_4pi'], B/(4*PI), 'Diagonal main term')
        close(row['error'], diagonal-B/(4*PI), 'Diagonal error arithmetic')
        close(row['bound_5pi_over_4'], 5*PI/4, 'Diagonal error budget')
        require(abs(number(row['error'])) <= number(row['bound_5pi_over_4'])
                and row['passed'] is True, 'Finite diagonal budget failed')

    new = records(fresh['squarefree_count_checks'], 'x', (1, 2, 3, 5, 10, 100, 1000, 10000), 'squarefree counts')
    old = records(saved['squarefree_count_checks'], 'x', [key[0] for key in new], 'saved squarefree counts')
    for (x,), row in new.items():
        count = sum(mobius(n)**2 for n in range(1, x+1, 2))
        require(row['odd_squarefree_count'] == old[(x,)]['odd_squarefree_count'] == count,
                'Wrong exact odd-squarefree count')
        close(row['error'], count-4*x/(PI**2), 'Squarefree error arithmetic')
        close(row['bound'], number('1.5')*number(x).sqrt(), 'Squarefree error budget')
        compare_fields(row, old[(x,)], ('error', 'bound'), 'squarefree counts')
        require(abs(number(row['error'])) <= number(row['bound']) and row['passed'] is True,
                'Finite squarefree count budget failed')

    new = records(fresh['integer_rounding_checks'], 'D', ('2.9', '5.5', '11.75'), 'integer rounding')
    old = records(saved['integer_rounding_checks'], 'D', ('2.9', '5.5', '11.75'), 'saved integer rounding')
    for (D,), row in new.items():
        n = int(number(D))
        require(row['floor_D'] == old[(D,)]['floor_D'] == n, 'Wrong rounded cutoff')
        compare_fields(row, old[(D,)], ('squared_norm', 'squared_bound'), 'integer rounding')
        close(row['squared_bound'], PI/(4*n*number(n).ln()**2), 'Rounding bound formula')
        require(-number('1e-60') <= number(row['squared_norm']) <= number(row['squared_bound'])
                and row['passed'] is True, 'Finite rounding inequality failed')

    cases = {(5, '1'), (11, '3/2'), (30, '5/4')}
    new = records(fresh['all_window_checks'], ('D', 'X_exact'), cases, 'all-window extension')
    old = records(saved['all_window_checks'], ('D', 'X_exact'), cases, 'saved all-window extension')
    for (D, Xtext), row in new.items():
        X = Fraction(Xtext)
        grid = {X, Fraction(D)} | {
            Fraction(n, m) for n in range(1, D+1, 2) if mobius(n)
            for m in range(1, int(Fraction(n)/X)+1, 2) if X < Fraction(n, m) < D}
        require(row['jump_intervals'] == old[(D, Xtext)]['jump_intervals'] == len(grid)-1,
                'All-window rational jump coverage changed')
        high_precision_identity(row, ('direct_window_energy', 'regrouped_window_energy'))
        compare_fields(row, old[(D, Xtext)], ('direct_window_energy', 'regrouped_window_energy'),
                       'all-window extension')
        require(number(row['direct_window_energy']) >= 0
                and 0 <= number(row['maximum_pointwise_difference']) < number('1e-60'),
                'All-window cell residual failed')
    return {'coordinate_pairs': 24, 'half_integer_coefficients': 12, 'positive_tail_cases': 11,
            'scale_average_cases': 3, 'diagonal_cases': 5, 'squarefree_cases': 8,
            'rounding_cases': 3, 'all_window_cases': 3,
            'reported_residual_ceiling': '1e-60', 'serialized_value_tolerance': '1e-55',
            'scope': 'Finite high-precision diagnostics; no interval certificate or infinite bound'}


def float_residual(row, field, left, right, ceiling):
    actual = abs(number(row[left])-number(row[right]))
    require(actual <= number(ceiling) and 0 <= number(row[field]) <= number(ceiling),
            'Independent finite numerical comparison failed: '+field)
    close(row[field], actual, 'Serialized residual consistency: '+field, absolute='2e-15')


def check_numeric(saved, fresh, location):
    require(fresh['status'] == 'PASSED_FINITE_DIAGNOSTICS'
            and number(fresh['boundary_tolerance']) == number('2e-9')
            and number(fresh['first_window_tolerance']) == number('2e-11'),
            'Numeric status or preregistered thresholds changed')
    require(fresh['infinite_bound_machine_verified'] is False
            and fresh['full_norm_bounded_subsequence_proved'] is False,
            'Unexpected numeric infinite-range verification claim')
    check_provenance(fresh, location, 'check_joint_boundary.py')
    new = records(fresh['boundary_and_first_window'], 'D', BOUNDARY_CUTOFFS, 'boundary/window cutoffs')
    old = records(saved['boundary_and_first_window'], 'D', BOUNDARY_CUTOFFS, 'saved boundary/window cutoffs')
    check_names = {
        'boundary_routes_agree', 'boundary_matches_displayed_value', 'window_routes_agree',
        'window_matches_displayed_value', 'window_inside_remaining_interval', 'U_within_elementary_bounds',
        'q_rate_finite_check', 'sqrt_majorant_finite_check', 'full_majorant_finite_check',
        'window_scalar_majorant_finite_check',
    }
    for (D,), row in new.items():
        require(row['passed'] is True and set(row['checks']) == check_names
                and all(value is True for value in row['checks'].values()), 'Reported finite check failed')
        compare_fields(row, old[(D,)], [key for key in row if key not in ('D', 'checks', 'passed')],
                       'boundary/window', binary=True)
        T = math.log(D)
        delta = math.sqrt(math.log(T))/(T*T)
        beta = math.pi/4
        b_E2 = 24*math.exp(-T)*T*T/math.log(T)+(math.pi**2/4)*math.exp(-T)/(T*T)
        formulas = {
            'T': T, 'delta': delta, 'D_times_delta': D*delta,
            'q_D_rate_bound': (1+2/beta)/T, 'U_upper_bound': 2/beta,
            'boundary_sqrt_bound_20': (math.pi/2)*math.sqrt(delta)+15/(T*math.sqrt(delta))+math.sqrt(b_E2),
            'boundary_bound_A': 256/math.sqrt(math.log(T)),
            'scalar_window_upper_bound': (4/(beta*beta))*D*(
                2-(math.log(3)**2+2*math.log(3)+2)/3)/(T*T),
        }
        for field, value in formulas.items():
            floating(row[field], value, 'Finite majorant formula '+field)
        reference_B, reference_W = BOUNDARY_REFERENCES[D]
        require(number(row['boundary_supplied']) == number(reference_B)
                and number(row['first_window_supplied']) == number(reference_W), 'Supplied diagnostic value changed')
        for residual, left, right, ceiling in (
            ('boundary_route_difference', 'boundary_period_integral', 'boundary_harmonic_recurrence', '2e-9'),
            ('boundary_supplied_difference', 'boundary_harmonic_recurrence', 'boundary_supplied', '2e-9'),
            ('first_window_route_difference', 'first_window_suffix', 'first_window_U_increments', '2e-11'),
            ('first_window_supplied_difference', 'first_window_suffix', 'first_window_supplied', '2e-11'),
        ):
            float_residual(row, residual, left, right, ceiling)
        for square, linear in (('boundary_period_integral', 'boundary_linear_period'),
                               ('boundary_harmonic_recurrence', 'boundary_linear_recurrence')):
            floating(row[square], number(row['delta'])*number(row[linear])**2, 'Boundary linear-functional square')
        require(0 <= number(row['max_point_kernel_difference']) < number('1e-10')
                and 0 <= number(row['max_increment_identity_difference']) < number('1e-10'),
                'Large pointwise diagnostic residual')
        boundary, window = number(row['boundary_harmonic_recurrence']), number(row['first_window_suffix'])
        require(T >= 10 and 0 < delta < 1/64 and D*delta > 3, 'Wrong localization range')
        require(number(row['U_min_over_1_through_D']) >= -number('1e-12')
                and number(row['U_min_over_1_through_D']) <= number(row['U_max_over_1_through_D'])
                <= number(row['U_upper_bound'])+number('1e-12'), 'Finite U bounds failed')
        require(abs(number(row['q_D'])-1) <= number(row['q_D_rate_bound'])+number('1e-12')
                and boundary >= 0 and window >= 0
                and boundary.sqrt() <= number(row['boundary_sqrt_bound_20'])+number('1e-12')
                and boundary < number(row['boundary_bound_A'])
                and window <= number(row['scalar_window_upper_bound'])+number('1e-12'),
                'Finite boundary or window inequality failed')

    new = records(fresh['discrete_norm'], 'D', (5, 11), 'large-truncation discrete norms')
    old = records(saved['discrete_norm'], 'D', (5, 11), 'saved large-truncation discrete norms')
    for (D,), row in new.items():
        require(row['N'] == 200000 and row['period'] == {5: 12, 11: 420}[D]
                and row['working_precision_digits_full_norm'] == 80 and row['passed'] is True,
                'Discrete-norm metadata changed')
        close(row['J_full_period'], old[(D,)]['J_full_period'], 'Saved 80-digit full-period norm', absolute='1e-50')
        fields = [key for key in row if key not in ('D', 'N', 'period', 'working_precision_digits_full_norm',
                                                   'J_full_period', 'passed')]
        compare_fields(row, old[(D,)], fields, 'large-truncation discrete norm', binary=True)
        references = NORM_REFERENCES[D]
        for field, reference in zip(('supplied_J', 'supplied_gap', 'supplied_tail_bound'), references):
            require(number(row[field]) == number(reference), 'Supplied discrete-norm value changed')
        floating(row['rho'], RHO, 'Numeric tail constant')
        floating(row['L_D'], coefficient_l1(D), 'Numeric coefficient l1 norm')
        floating(row['tail_upper_bound'], RHO**2*coefficient_l1(D)**2/(row['N']-1), 'Numeric tail bound formula')
        close(row['gap'], number(row['J_full_period'])-number(row['K_partial_norm_binary64']),
              'Numeric gap arithmetic', absolute='2e-15')
        require(number(row['J_full_period']) > 0 and number(row['K_partial_norm_binary64']) > 0
                and -number('2e-13') <= number(row['gap']) <= number(row['tail_upper_bound'])+number('2e-13'),
                'Large-truncation positivity or tail budget failed')
        for residual, left, right, ceiling in (
            ('J_supplied_difference', 'J_full_period', 'supplied_J', '2e-12'),
            ('gap_supplied_difference', 'gap', 'supplied_gap', '2e-13'),
            ('bound_supplied_difference', 'tail_upper_bound', 'supplied_tail_bound', '2e-13'),
        ):
            float_residual(row, residual, left, right, ceiling)
    return {'boundary_and_window_cutoffs': list(BOUNDARY_CUTOFFS),
            'independent_boundary_routes': 2, 'independent_first_window_routes': 2,
            'full_norm_cutoffs': [5, 11], 'positive_tail_truncation': 200000,
            'boundary_route_tolerance': '2e-9', 'window_route_tolerance': '2e-11',
            'scope': 'Binary64 diagnostics and high-precision full-period norms; no interval or all-D certificate'}


VALIDATORS = {'boundary': check_boundary, 'discrete': check_discrete, 'numeric': check_numeric}


def crosscheck_reports(reports):
    independent = {row['D']: row['J_full_period'] for row in reports['discrete']['positive_tail_checks']}
    for row in reports['numeric']['discrete_norm']:
        close(row['J_full_period'], independent[row['D']], 'Full-period norm between independent programs',
              absolute='1e-50')
    return {'independent_full_norm_cutoffs': [5, 11], 'tolerance': '1e-50', 'status': 'PASSED'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_joint_boundary')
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
        'scope': 'Complete package integrity, exact endpoint arithmetic and named finite diagnostics',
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
