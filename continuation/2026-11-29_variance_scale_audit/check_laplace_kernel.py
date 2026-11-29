"""Finite checks of the Laplace kernel and a counting counterexample.

The infinite identities are justified in KERNEL_AND_PHASE_AUDIT_RU.md.
Numerical checks here do not prove a bound on the full family J(D).
"""
from pathlib import Path
import json
import math
import hashlib
import time
import mpmath as mp

started = time.perf_counter()
mp.mp.dps = 70
ROOT = Path(__file__).resolve().parent

def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def mobius(n):
    sign = 1
    prime = 2
    while prime * prime <= n:
        if n % prime == 0:
            n //= prime
            sign = -sign
            if n % prime == 0:
                return 0
        prime += 1
    return -sign if n > 1 else sign

def kernel(x, v):
    first = int(mp.ceil(x))
    if first % 2 == 0:
        first += 1
    return chi(first) * mp.exp(-(first - x) * v) / (1 + mp.exp(-2*v))

def fourier_coefficient(index, v):
    omega = mp.pi * index / 2
    return sum(mp.quad(lambda x: kernel(x, v) * mp.exp(-1j*omega*x),
                       [k-1, k]) for k in range(1, 5)) / 4

def exact_coefficient(index, v):
    return -1j * chi(index) / (2 * (v - 1j*mp.pi*index/2))

def character_tail(first):
    if first % 2 == 0:
        first += 1
    return chi(first) * (mp.digamma(mp.mpf(first+2)/4)
                         - mp.digamma(mp.mpf(first)/4)) / 4

D = 10
coefficients = [mp.mpf(0)] + [mobius(n)*chi(n)*mp.log(mp.mpf(D)/n)/mp.log(D)
                              for n in range(1, D+1)]
fourier_checks = []
for v in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(3)]:
    for index in [-7, -3, -1, 0, 1, 2, 5]:
        measured = fourier_coefficient(index, v)
        expected = exact_coefficient(index, v)
        residual = abs(measured - expected)
        assert residual < mp.mpf('1e-55')
        fourier_checks.append({'index': index, 'v': str(v),
                               'residual': mp.nstr(residual, 12)})

laplace_checks = []
for r in [2, 5, 11, 25]:
    Y = mp.mpf(r) - mp.mpf('0.5')
    direct = sum(coefficients[n]/n * character_tail((r+n-1)//n)
                 for n in range(1, D+1))
    integrated = mp.quad(lambda w: mp.exp(-Y*w)*sum(
        coefficients[n]*kernel(Y/n, n*w) for n in range(1, D+1)), [0, 1, mp.inf])
    residual = abs(direct-integrated)
    assert residual < mp.mpf('1e-55')
    laplace_checks.append({'D': D, 'r': r, 'Y': str(Y),
                           'B_direct': mp.nstr(direct, 60),
                           'B_laplace': mp.nstr(integrated, 60),
                           'residual': mp.nstr(residual, 12)})

a1, a2, b1, b2, cutoff, T = 301, 501, 3, 5, 7, 7
h = a1*b2-a2*b1
assert all(n % 2 for n in (a1,a2,b1,b2))
assert math.gcd(a1,b1) == math.gcd(a2,b2) == math.gcd(a1,a2) == 1
assert h == 2
assert h < 4*mp.mpf(b1)*b2/(mp.pi*T)
assert 1 > mp.mpf(cutoff)/max(a1,a2)
assert mp.log(mp.mpf(cutoff)/b1) > 0
assert mp.log(mp.mpf(cutoff)/b2) > 0

expectation_path = next(ROOT/name for name in ('KERNEL_EXPECTATIONS.md', 'EXPECTATIONS.md')
                        if (ROOT/name).exists())

result = {
    'working_precision_decimal_digits': mp.mp.dps,
    'expectations_sha256': hashlib.sha256(expectation_path.read_bytes()).hexdigest(),
    'scope': 'Finite kernel checks and a counting counterexample; no uniform J bound',
    'fourier_coefficient_checks': fourier_checks,
    'individual_B_checks': laplace_checks,
    'counting_counterexample': {
        'D': cutoff, 'T': T, 'a1': a1, 'a2': a2, 'b1': b1, 'b2': b2,
        'h': h, 'actual_count_at_least': 1,
        'claimed_upper_bound': f'{cutoff}/{max(a1,a2)}',
        'close_frequency_condition': True,
        'both_reduced_frequency_amplitudes_nonzero': True,
        'status': 'COUNTEREXAMPLE_CONFIRMED'},
    'elapsed_seconds': time.perf_counter()-started,
    'status': 'PASSED',
}
(ROOT/'laplace_kernel_checks.json').write_text(
    json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
print(json.dumps({'status':'PASSED', 'fourier_checks':len(fourier_checks),
                  'individual_B_checks':len(laplace_checks),
                  'counting_counterexample':'CONFIRMED'}, ensure_ascii=False))
