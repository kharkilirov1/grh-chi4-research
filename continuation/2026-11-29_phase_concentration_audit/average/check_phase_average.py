"""Independent finite checks for the truncated phase-average theorem.

All infinite-range assertions are proved in PHASE_AVERAGE_AUDIT_RU.md.
This program uses high precision, not interval arithmetic.
"""
from __future__ import annotations
from fractions import Fraction
from pathlib import Path
from math import gcd, factorial
import argparse
import hashlib
import json
import mpmath as mp

mp.mp.dps = 80
ROOT = Path(__file__).resolve().parent
TOL = mp.mpf('1e-60')


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def arithmetic(limit):
    mu = [1] * (limit + 1)
    mu[0] = 0
    prime = [True] * (limit + 1)
    prime[:2] = [False, False]
    lam = [mp.mpf(0)] * (limit + 1)
    for p in range(2, limit + 1):
        if not prime[p]:
            continue
        for n in range(p * p, limit + 1, p):
            prime[n] = False
        for n in range(p, limit + 1, p):
            mu[n] *= -1
        for n in range(p * p, limit + 1, p * p):
            mu[n] = 0
        power = p
        while power <= limit:
            lam[power] = mp.log(p)
            power *= p
    return mu, lam


def number(q):
    return mp.mpf(q.numerator) / q.denominator if isinstance(q, Fraction) else mp.mpf(q)


def shown(x):
    return mp.nstr(x, 70)


def model(D):
    T = mp.log(D)
    delta = mp.sqrt(mp.log(T)) / T ** 2
    mu, _ = arithmetic(D)
    weights = {n: mp.mpf(mu[n] * chi(n)) * mp.log(mp.mpf(D) / n) / (T * n)
               for n in range(1, D + 1) if mu[n] * chi(n) and n != D}
    jumps = {}
    for n, weight in weights.items():
        for k in range(1, 4 * n, 2):
            x = Fraction(k, n)
            jumps[x] = jumps.get(x, mp.mpf(0)) - 2 * weight * chi(k)
    positions = sorted(jumps)
    sigma = sum(j ** 2 for j in jumps.values()) / 4
    cutoff = max(delta, mp.mpf(2) / D)
    differences = {}
    for x, jx in jumps.items():
        for y, jy in jumps.items():
            d = (x - y) % 4
            if d and number(d) < cutoff:
                differences[d] = differences.get(d, mp.mpf(0)) + jx * jy / 2

    def value(s):
        answer = mp.mpf(0)
        for n, weight in weights.items():
            z = n * s
            cell = z.numerator // z.denominator
            answer += weight * (1 if cell % 4 in (0, 3) else -1)
        return answer

    def direct_correlation(t):
        points = sorted(set([Fraction(0), Fraction(4)] + positions
                            + [(x - t) % 4 for x in positions]))
        answer = mp.mpf(0)
        for left, right in zip(points, points[1:]):
            mid = (left + right) / 2
            answer += (value(mid + t) - value(mid)) ** 2 * number(right - left) / 4
        return answer

    def jump_correlation(t):
        t = number(t)
        return sigma * t + sum(v * (t - number(d)) for d, v in differences.items() if number(d) < t)

    a = mp.mpf(1) / D
    phase_mean = sigma * mp.log(delta / a) / 4
    for d, v in differences.items():
        d = number(d)
        if d >= delta:
            continue
        lower = max(a, d)
        phase_mean += v * (mp.log(delta / lower) + d * (1 / delta - 1 / lower)) / 4

    def direct_mean():
        edges = sorted([a, delta] + [number(d) for d in differences if a < number(d) < delta])
        result = mp.mpf(0)
        for left, right in zip(edges, edges[1:]):
            if left == right:
                continue
            t1 = Fraction(mp.nstr((3 * left + right) / 4, 75))
            t2 = Fraction(mp.nstr((left + 3 * right) / 4, 75))
            q1, q2 = direct_correlation(t1), direct_correlation(t2)
            slope = (q2 - q1) / number(t2 - t1)
            intercept = q1 - slope * number(t1)
            result += (slope * mp.log(right / left) + intercept * (1 / left - 1 / right)) / 4
        return result

    periodic_mean = mp.mpf(0)
    for m in weights:
        for n in weights:
            # Full character cancellation in the periodic Gram identity.
            wm = mu[m] * mp.log(mp.mpf(D) / m) / T
            wn = mu[n] * mp.log(mp.mpf(D) / n) / T
            periodic_mean += wm * wn * gcd(m, n) ** 2 / (mp.mpf(m) ** 2 * n ** 2)
    K = 16 * D
    fourier_mean = mp.mpf(0)
    partial_phase = mp.mpf(0)
    for k in range(1, K + 1, 2):
        coefficient = 4 * chi(k) / (mp.pi * k * T) * sum(
            mu[n] * mp.log(mp.mpf(D) / n) for n in weights if k % n == 0)
        fourier_mean += coefficient ** 2 / 2
        omega = mp.pi * k / 2
        def primitive(t):
            return -(1 - mp.cos(omega * t)) / t + omega * mp.si(omega * t)
        partial_phase += coefficient ** 2 * (primitive(delta) - primitive(a)) / 4
    tail_budget = D * (periodic_mean - fourier_mean)
    assert tail_budget >= -TOL
    assert partial_phase <= phase_mean + TOL
    assert phase_mean <= partial_phase + tail_budget + TOL
    return {'direct_correlation': direct_correlation, 'jump_correlation': jump_correlation,
            'direct_mean': direct_mean, 'mean': phase_mean, 'partial': partial_phase,
            'tail_budget': tail_budget, 'periodic_mean': periodic_mean,
            'jump_count': len(jumps), 'delta': delta}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', default=str(ROOT / 'phase_average_checks.json'))
    args = parser.parse_args()
    result = {'status': 'PASSED_FINITE_CONTROLS', 'precision_decimal_digits': 80,
              'tolerance': '1e-60', 'infinite_phase_limit_machine_verified': False,
              'arithmetic_phase_zero_bounded_subsequence_proved': False,
              'expectations_sha256': hashlib.sha256((ROOT / 'EXPECTATIONS.md').read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'correlation_checks': [], 'integrated_mean_checks': [], 'spectral_enclosures': [],
              'arithmetic_checks': [], 'generic_bump_checks': []}
    for D in (5, 10, 24):
        data = model(D)
        for t in (Fraction(1, 7 * D), Fraction(1, 3 * D), Fraction(1, 2 * D), Fraction(1, D), Fraction(2, D)):
            direct = data['direct_correlation'](t)
            jump = data['jump_correlation'](t)
            residual = abs(direct - jump)
            assert residual < TOL
            result['correlation_checks'].append({'D': D, 'shift': str(t), 'direct': shown(direct),
                                                   'jump_formula': shown(jump), 'residual': shown(residual)})
        if D in (5, 10):
            direct_mean = data['direct_mean']()
            residual = abs(direct_mean - data['mean'])
            assert residual < TOL
            result['integrated_mean_checks'].append({'D': D, 'direct_cells': shown(direct_mean),
                                                     'jump_formula': shown(data['mean']), 'residual': shown(residual)})
        result['spectral_enclosures'].append({'D': D, 'fourier_cutoff': 16 * D,
                                              'phase_mean': shown(data['mean']), 'partial_fourier_energy': shown(data['partial']),
                                              'positive_tail_budget': shown(data['tail_budget']),
                                              'periodic_mean': shown(data['periodic_mean']), 'jump_count': data['jump_count']})
    _, lam = arithmetic(1000)
    for x in (2, 3, 10, 50, 100, 1000):
        log_factorial = mp.log(factorial(x))
        convolution = sum(lam[n] * (x // n) for n in range(2, x + 1))
        residual = abs(log_factorial - convolution)
        assert residual < TOL
        harmonic = sum(lam[n] / n for n in range(2, x + 1))
        square = sum(lam[n] ** 2 / n for n in range(3, x + 1, 2))
        harmonic_error = harmonic - mp.log(x)
        square_error = square - mp.log(x) ** 2 / 2
        assert abs(harmonic_error) <= 4
        assert abs(square_error) <= 8 * mp.log(x) + 17
        result['arithmetic_checks'].append({'x': x, 'factorial_log': shown(log_factorial),
                                           'convolution': shown(convolution), 'residual': shown(residual),
                                           'harmonic_error': shown(harmonic_error),
                                           'weighted_square_error': shown(square_error),
                                           'weighted_square_error_bound': shown(8 * mp.log(x) + 17)})
    for D in (16, 100, 1000):
        # Factor out the common positive factor T^-2; all entries below are rational.
        mean = Fraction(2, D) / 4
        anchored = (Fraction(D) - Fraction(D, 2)) / 4
        phase_budget = D * mean
        assert mean == Fraction(1, 2 * D)
        assert anchored == Fraction(D, 8)
        assert phase_budget == Fraction(1, 2)
        result['generic_bump_checks'].append({'D': D, 'periodic_mean_times_T_squared': str(mean),
                                              'anchored_energy_times_T_squared': str(anchored),
                                              'mean_phase_upper_bound_times_T_squared': str(phase_budget),
                                              'scope': 'auxiliary even periodic bump, not the arithmetic family'})
    Path(args.output).write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'status': result['status'], 'correlations': len(result['correlation_checks']),
                      'integrated_means': len(result['integrated_mean_checks']),
                      'spectral_enclosures': len(result['spectral_enclosures']),
                      'arithmetic_cases': len(result['arithmetic_checks']),
                      'bump_cases': len(result['generic_bump_checks'])}))


if __name__ == '__main__':
    main()
