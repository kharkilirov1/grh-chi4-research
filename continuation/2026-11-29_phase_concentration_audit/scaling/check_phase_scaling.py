"""Exact finite controls for phase averaging and arithmetic scale differences.

No floating arithmetic or numerical logarithms are used. A formal logarithm is
stored by its rational coefficients at log(prime); unique factorization makes
these comparisons exact for positive rational arguments.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
import hashlib
import json
from math import gcd

HERE = Path(__file__).resolve().parent


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


@lru_cache(maxsize=None)
def factors(n):
    result = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        result[n] = result.get(n, 0) + 1
    return result


def mu(n):
    data = factors(n)
    return 0 if any(e > 1 for e in data.values()) else (-1) ** len(data)


def r(t):
    t = F(t)
    return 1 if (t.numerator // t.denominator) % 4 in (0, 3) else -1


def add(a, b, multiplier=F(1)):
    for p, v in b.items():
        a[p] = a.get(p, F(0)) + multiplier * v
        if a[p] == 0:
            del a[p]
    return a


def log_expr(x):
    x = F(x)
    if x <= 0:
        raise ValueError('Log argument must be positive')
    out = {p: F(e) for p, e in factors(x.numerator).items()}
    return add(out, {p: F(e) for p, e in factors(x.denominator).items()}, F(-1))


@lru_cache(maxsize=None)
def terms(D, exclude):
    data = []
    for n in range(1, D.numerator // D.denominator + 1):
        if gcd(n, exclude) != 1:
            continue
        a = mu(n) * chi(n)
        if a:
            data.append((n, F(a, n), log_expr(D / n)))
    return data


def raw_family(D, t, exclude=1):
    out = {}
    for n, coefficient, logs in terms(F(D), exclude):
        add(out, logs, coefficient * r(n * t))
    return out


def orbit_average(D, t, M):
    out = {}
    for j in range(M):
        add(out, raw_family(D, t + F(4 * j, M)), F(1, M))
    return out


def serialize(expr):
    return {str(p): str(expr[p]) for p in sorted(expr)}


def digest(expr):
    return hashlib.sha256(json.dumps(serialize(expr), sort_keys=True).encode()).hexdigest()


def equality_record(left, right, **parameters):
    difference = add(dict(left), right, F(-1))
    if difference:
        raise AssertionError((parameters, serialize(difference)))
    return {**parameters, 'coefficient_count': len(left),
            'left_sha256': digest(left), 'right_sha256': digest(right),
            'nonzero_difference_coefficients': 0}


def divisors(M):
    return [d for d in range(1, M + 1) if M % d == 0]


def scale_weight(D, n, M):
    out = {}
    for d in divisors(M):
        if n * d <= D:
            add(out, log_expr(D / (n * d)), F(mu(d)))
    return out


def trapezoid(y, p, q):
    assert p < q
    if y <= 1 or y >= p * q:
        return {}
    if y <= p:
        return log_expr(y)
    if y <= q:
        return log_expr(p)
    return log_expr(F(p * q) / y)


def finite_step(t):
    return sum((F((-1) ** n, n * (n + 1)) * r(n * t)
                for n in range(1, 10)), F(0))


def run():
    wave_cases = []
    for p in (3, 5, 7, 11):
        for n in range(1, 23):
            points = sorted({F(0), F(17, 1009), F(1, 3), F(1), F(3),
                             F(4, 5), F(4), F(1, n), F(3, n)})
            for t in points:
                left = sum((F(r(n * (t + F(4 * j, p))), p) for j in range(p)), F(0))
                right = F(r(n * t)) if n % p == 0 else F(chi(p) * r(p * n * t), p)
                assert left == right, (p, n, t, left, right)
            wave_cases.append({'p': p, 'n': n, 'tested_phases': [str(t) for t in points],
                               'maximum_absolute_residual': '0'})

    single = []
    for p in (3, 5, 7, 11):
        for D in map(F, (2, 5, 11, 50, 100, F(201, 2))):
            for t in (F(0), F(17, 1009), F(1, 3), F(1), F(3), F(4, 5)):
                left = orbit_average(D, t, p)
                right = add(raw_family(D, p * t, p), raw_family(D / p, p * t, p), F(-1))
                right = {k: v * F(chi(p), p) for k, v in right.items()}
                single.append(equality_record(left, right, p=p, D=str(D), t=str(t)))

    multiple = []
    trapezoids = []
    low_cancellations = []
    for M in (15, 21, 35, 105):
        for D in map(F, (5, 30, 100, F(201, 2))):
            for t in (F(0), F(17, 1009), F(1, 3)):
                left = orbit_average(D, t, M)
                right = {}
                for d in divisors(M):
                    add(right, raw_family(D / d, M * t, M), F(chi(M) * mu(d), M))
                multiple.append(equality_record(left, right, M=M, D=str(D), t=str(t)))
            primes = sorted(factors(M))
            for n in range(1, int(D) + 1):
                weight = scale_weight(D, n, M)
                if n <= D / M:
                    assert not weight
                    low_cancellations.append({'M': M, 'D': str(D), 'n': n,
                                              'nonzero_weight_coefficients': 0})
                if len(primes) == 2:
                    direct = trapezoid(D / n, *primes)
                    trapezoids.append(equality_record(weight, direct, M=M, D=str(D), n=n))

    variances = []
    nonzero_point_cross = None
    for p in (3, 5, 7):
        for s in (F(0), F(1, 7), F(17, 31)):
            for t in (F(1, 17), F(2, 7), F(1), F(3, 2)):
                increments = [finite_step(s + F(4 * j, p) + t) -
                              finite_step(s + F(4 * j, p)) for j in range(p)]
                projected = sum(increments, F(0)) / p
                left = sum((v * v for v in increments), F(0)) / p
                complement = sum(((v - projected) ** 2 for v in increments), F(0)) / p
                assert left == projected ** 2 + complement
                variances.append({'p': p, 's': str(s), 't': str(t),
                                  'orbit_mean_square': str(left),
                                  'projected_square': str(projected ** 2),
                                  'complement_mean_square': str(complement)})
                point_cross = 2 * projected * (increments[0] - projected)
                if nonzero_point_cross is None and point_cross:
                    nonzero_point_cross = {'p': p, 's': str(s), 't': str(t),
                                          'original_increment_square': str(increments[0] ** 2),
                                          'projected_square': str(projected ** 2),
                                          'complement_square': str((increments[0] - projected) ** 2),
                                          'cross_term': str(point_cross)}
    assert nonzero_point_cross is not None

    coherent = []
    for M in (3, 5, 15, 105):
        for N in (1, 2, 10, 100):
            D = 4 * M * N
            ks = [2 * M * ell + 1 for ell in range(N, 2 * N)]
            assert all(k % 2 == 1 and gcd(k, M) == 1 and F(D, 2) < k < D for k in ks)
            assert all(F(k * 2, D) >= 1 and F(k * 3, D) <= 3 for k in ks)
            global_pi2_coefficient = F(sum(ks), 16 * M * N * N)
            assert global_pi2_coefficient <= F(3, 16)
            point_lower = F(D, 24 * M)
            assert point_lower == F(N, 6)
            coherent.append({'M': M, 'N': N, 'D': D,
                             'global_average_upper_coefficient_of_pi_squared': str(global_pi2_coefficient),
                             'global_uniform_coefficient_of_pi_squared': '3/16',
                             'phase_zero_energy_lower_bound_when_3_over_D_below_delta': str(point_lower),
                             'all_prime_projection_outputs': 'zero'})

    actual_spikes = []
    actual_spike_increments = []
    for D in map(F, (2, 5, 11, 50, 100, F(201, 2))):
        G2 = {}
        for n in range(1, int(D) + 1, 2):
            add(G2, log_expr(D / n), F(mu(n), n))
        for offset in (F(-7, 4), F(-3, 2), F(-1, 2), F(1, 2), F(3, 2), F(7, 4)):
            v = 1 + offset / D
            left = raw_family(D, v)
            right = {p: coefficient * (1 if offset < 0 else -1) for p, coefficient in G2.items()}
            actual_spikes.append(equality_record(left, right, D=str(D), offset_over_D=str(offset)))
        s = 1 - F(1, 2) / D
        for step in (F(1), F(3, 2), F(2)):
            left = add(raw_family(D, s + step / D), raw_family(D, s), F(-1))
            right = {p: -2 * coefficient for p, coefficient in G2.items()}
            actual_spike_increments.append(equality_record(left, right, D=str(D), t_times_D=str(step)))

    return {'status': 'PASSED_EXACT_FINITE_CHECKS',
            'arithmetic': 'fractions and symbolic rational coefficients of log(prime)',
            'floating_point_used': False,
            'infinite_uniform_bound_proved': False,
            'new_lean_declarations': False,
            'original_user_zip_checked': False,
            'expectations_sha256': hashlib.sha256((HERE/'EXPECTATIONS.md').read_bytes()).hexdigest(),
            'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'wave_cases': wave_cases,
            'single_prime_identity_cases': single,
            'multiple_prime_identity_cases': multiple,
            'trapezoid_weight_cases': trapezoids,
            'annular_low_cancellation_cases': low_cancellations,
            'orbit_variance_cases': variances,
            'pointwise_cross_term_counterexample': nonzero_point_cross,
            'coherent_kernel_counterexample_cases': coherent,
            'actual_family_phase_spike_cases': actual_spikes,
            'actual_family_spike_increment_cases': actual_spike_increments,
            'counts': {'wave_groups': len(wave_cases),
                       'wave_point_checks': sum(len(x['tested_phases']) for x in wave_cases),
                       'single_prime_cases': len(single), 'multiple_prime_cases': len(multiple),
                       'trapezoid_cases': len(trapezoids), 'annular_low_cancellations': len(low_cancellations),
                       'variance_cases': len(variances), 'coherent_cases': len(coherent),
                       'actual_spike_cases': len(actual_spikes),
                       'actual_spike_increment_cases': len(actual_spike_increments)}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=HERE/'phase_scaling_checks.json')
    args = parser.parse_args()
    result = run()
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': result['status'], 'counts': result['counts'],
                      'pointwise_cross_term_counterexample': result['pointwise_cross_term_counterexample']}))
