"""Independent finite arithmetic audit of the two supplied Qwen responses.

All Lambda bounds use integer arithmetic, with a directed decimal enclosure.
Projection energies are imported finite diagnostics, not interval certificates.
"""
from pathlib import Path
from fractions import Fraction
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
DS = sorted({3 * 2**k * factor for k in range(3, 9) for factor in (1, 4, 16)})
LIMIT = 3 * max(DS)
SCALE = 10**30


def chi4(n):
    return (0, 1, 0, -1)[n % 4]


def chi3(n):
    return (0, 1, -1)[n % 3]


def prime_sieve(n):
    mu = [1] * (n + 1)
    mu[0] = 0
    prime = [True] * (n + 1)
    prime[:2] = [False, False]
    for p in range(2, n + 1):
        if prime[p]:
            for j in range(p, n + 1, p):
                mu[j] *= -1
            for j in range(2*p, n + 1, p):
                prime[j] = False
            for j in range(p*p, n + 1, p*p):
                mu[j] = 0
    return mu


def factor_control(n):
    m, mu, arith = n, 1, 1
    p = 2
    while p*p <= m:
        power = 0
        while m % p == 0:
            m //= p
            power += 1
        if power:
            mu = 0 if power > 1 else -mu
            arith *= chi4(p)**power * chi3(p)**(power-1) * (chi3(p)-1)
        p += 1
    if m > 1:
        mu *= -1
        arith *= chi4(m) * (chi3(m)-1)
    return mu, arith


def decimal_scaled(n):
    return f'{n // SCALE}.{n % SCALE:030d}'


def enclosure(prefix, D):
    low, errors = 0, 0
    for m in range(D+1, 3*D+1):
        numerator = (prefix[m] - prefix[D])**2 * SCALE
        q, r = divmod(numerator, m*(m+1))
        low += q
        errors += bool(r)
    return {'lower': decimal_scaled(low), 'upper': decimal_scaled(low+errors),
            'approx': (low + errors/2) / SCALE}


def prefix_sum(values):
    result, total = [], 0
    for v in values:
        total += v
        result.append(total)
    return result


def main():
    mu = prime_sieve(LIMIT)
    b = [mu[n] * chi4(n) for n in range(LIMIT + 1)]
    a = [0] * (LIMIT + 1)
    for d in range(1, LIMIT+1):
        if b[d]:
            for m in range(1, LIMIT//d+1):
                a[d*m] += b[d] * chi4(m) * chi3(m)
    for n in range(1, LIMIT+1):
        expected_mu, expected_a = factor_control(n)
        assert (mu[n], a[n]) == (expected_mu, expected_a), n
    Mb, Ma = prefix_sum(b), prefix_sum(a)
    Q, A = prefix_sum([abs(x) for x in b]), prefix_sum([abs(x) for x in a])
    values = []
    for D in DS:
        lb, la = enclosure(Mb, D), enclosure(Ma, D)
        values.append({'D':D, 'M_b_D':Mb[D], 'M_a_D':Ma[D], 'Q_D':Q[D], 'A_D':A[D],
                       'lambda_b':lb, 'lambda_a':la, 'sqrt_lambda_b':math.sqrt(lb['approx']),
                       'lambda_b_times_D':D*lb['approx'], 'A_over_D':A[D]/D})
    exact24 = sum((Fraction((Mb[m]-Mb[24])**2, m*(m+1)) for m in range(25,73)), Fraction())
    source = HERE / 'input/dyadic_summary.json'
    data = json.loads(source.read_text())
    levels = {r['k']:r for r in data['levels']}
    actual = []
    for k in range(3,9):
        r, nxt = levels[k], levels[k+1]
        N = r['N']
        drop = r['delta'] - nxt['delta']
        edrop = r['epsilon'] - nxt['epsilon']
        targetH = math.sqrt(r['delta']*edrop)
        modelA = 0.155568*math.log(2)/(math.log(N)*math.log(2*N))
        modelB = 0.153*math.log(2)/(math.log(N)*math.log(2*N))
        row = {'k':k, 'N':N, 'delta':r['delta'], 'delta_drop':drop,
               'epsilon_drop':edrop,'H_normalizer':targetH,
               'model_A_delta_drop':modelA,'model_B_delta_drop':modelB,'truncations':[]}
        for factor in (1,4,16):
            D = factor*N
            bound1 = math.sqrt(drop/(D+1))*(1+Q[D])
            boundH = math.sqrt(drop/(D+1))*(1+A[D])
            row['truncations'].append({'D':D,'Q':Q[D],'A':A[D], 'bound_R1':bound1,
                'bound_RH':boundH,'bound_R1_over_delta_drop':bound1/drop,
                'bound_R1_over_H_normalizer':bound1/targetH,'bound_RH_over_H_normalizer':boundH/targetH})
        actual.append(row)
    report = {'scope':'Exact arithmetic Lambda sums with 30-digit outward enclosures; floating projection diagnostics from the pinned repository',
        'source_commit':'c2953c03b03303b6caee1dc19a72105824107bdf',
        'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'coefficient_independent_control_n':LIMIT,
        'prime_power_controls':{str(n):a[n] for n in [5,9,25,45,125]},
        'M_b_24':Mb[24], 'lambda_b_24_exact':str(exact24),
        'c_a':8*math.sqrt(3)/(9*math.pi), 'lambda_values':values,'actual_projection_scales':actual}
    (HERE/'finite_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ['coefficient_independent_control_n','prime_power_controls','M_b_24','lambda_b_24_exact','c_a']},indent=2))
    print('D Q A Lambda_b Lambda_a sqrt(Lambda_b)')
    for r in values:
        print(r['D'],r['Q_D'],r['A_D'],f"{r['lambda_b']['approx']:.12f}",f"{r['lambda_a']['approx']:.12f}",f"{r['sqrt_lambda_b']:.9f}")
    print('k N actual_Delta_delta modelA modelB H_normalizer')
    for r in actual:
        print(r['k'],r['N'],*[f"{r[t]:.12f}" for t in ['delta_drop','model_A_delta_drop','model_B_delta_drop','H_normalizer']])


if __name__ == '__main__':
    main()
