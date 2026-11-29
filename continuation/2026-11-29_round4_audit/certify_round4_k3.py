"""Independent Arb audit of Round 4 R1 and RH, k=3, D=24,96,384.

No floating projection coefficients, binary matrices or high_k13 values are used.
G/G pairings use the complete finite cotangent identity.
G/H12 pairings use an independent exact rational partition and a digamma sum.
All calculations are rigorous balls through python-flint/Arb, at 224 bits.
"""
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
import time
import flint
from flint import arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 224
PI = arb.pi()


def mid_s4(a, b):
    r = a % (4*b)
    return arb(1)/2 if r in (b, 3*b) else arb(int(b < r < 3*b))


def cot_part(p, q):
    return sum(((1 if m % 4 == 1 else -1) * mid_s4(p*m, q)
                * (PI*m/(4*q)).cot() for m in range(1, 2*q, 2)), arb(0))


def gram(n):
    Q = []
    for q in range(1, n+1):
        odds = list(range(1, 2*q, 2))
        cot = [(1 if m % 4 == 1 else -1)*(PI*m/(4*q)).cot() for m in odds]
        Q.append([sum((mid_s4(p*m, q)*v for m, v in zip(odds, cot)), arb(0))
                  for p in range(1, n+1)])
    return arb_mat(n, n, [(Q[j][i]+Q[i][j])*PI/(4*n)
                          for i in range(n) for j in range(n)])


def cross(n, d):
    result = []
    for i in range(1, n+1):
        g = math.gcd(i*d, n)
        p, q, L = i*d//g, n//g, n*d//g
        result.append(PI*(cot_part(p, q)+cot_part(q, p))/(4*L))
    return result


def chi12(n):
    return 1 if n % 12 in (1, 11) else -1 if n % 12 in (5, 7) else 0


def s12_at_noninteger(x):
    m = x.numerator // x.denominator
    return sum(chi12(r) for r in range(1, m % 12 + 1))


@lru_cache(maxsize=None)
def digamma_quarter(x):
    return (arb(x.numerator)/(4*x.denominator)).digamma()


def cross_h12(n, j):
    # z = 1/(n*x). Both S(j*z) and S12(n*z) have period 4 for 3|n.
    # Integral over translated cells uses
    # sum_{r>=0} int_a^b dz/(z+4r)^2 = [psi(b/4)-psi(a/4)]/4.
    assert n % 3 == 0
    breaks = {Fraction(0), Fraction(4)}
    breaks.update(Fraction(m, j) for m in range(1, 4*j, 2))
    breaks.update(Fraction(m, n) for m in range(1, 4*n) if chi12(m))
    breaks = sorted(breaks)
    result = arb(0)
    for left, right in zip(breaks, breaks[1:]):
        mid = (left+right)/2
        t4 = j*mid
        r4 = (t4.numerator // t4.denominator) % 4
        value = int(r4 in (1, 2))*s12_at_noninteger(n*mid)
        if value:
            assert left > 0
            result += value*(digamma_quarter(right)-digamma_quarter(left))/(4*n)
    return result


def mobius(n):
    p, value = 2, 1
    while p*p <= n:
        if n % p == 0:
            n //= p
            value = -value
            if n % p == 0:
                return 0
        p += 1
    return -value if n > 1 else value


def bcoeff(n):
    return mobius(n)*(0, 1, 0, -1)[n % 4]


def acoeff(n):
    return sum(bcoeff(d)*chi12(n//d) for d in range(1, n+1) if n % d == 0)


def interval(x):
    return {'arb': str(x), 'lower_rational': str(x.lower().fmpq()),
            'upper_rational': str(x.upper().fmpq())}


def main():
    start = time.monotonic()
    states, coeffs = [], []
    for n in (24, 48):
        G = gram(n)
        ell1 = [PI*j/(4*n) for j in range(1, n+1)]
        ellH = [cross_h12(n, j) for j in range(1, n+1)]
        rhs = arb_mat(n, 2, [v for pair in zip(ell1, ellH) for v in pair])
        sol = G.solve(rhs, algorithm='precond')
        assert all(sol[i, j].is_finite() for i in range(n) for j in range(2))
        delta = 1-sum((ell1[i]*sol[i, 0] for i in range(n)), arb(0))
        eta_projection = sum((ellH[i]*sol[i, 0] for i in range(n)), arb(0))
        eps_projection = sum((ellH[i]*sol[i, 1] for i in range(n)), arb(0))
        states.append((delta, eta_projection, eps_projection))
        coeffs.append(sol)
        print('Certified independent systems', n, 'seconds', time.monotonic()-start, flush=True)
    drop = states[0][0]-states[1][0]
    eta_drop = states[1][1]-states[0][1]
    eps_drop = states[1][2]-states[0][2]
    hscale = (states[0][0]*eps_drop).sqrt()
    c = [coeffs[1][i,0]-(coeffs[0][i//2,0] if i % 2 else 0) for i in range(48)]
    mean = sum(c, arb(0))/2
    totals = [arb(0), arb(0)]
    moment_prefix = [arb(0), arb(0)]
    cuts = []
    imported = json.loads((HERE/'input/round4_truncation_results.json').read_text())
    diagnostics = imported['steps_k3_to_8'][0]
    comparisons = []
    for d in range(1, 385):
        b, a = bcoeff(d), acoeff(d)
        if b or a:
            if 24 % d == 0:
                e = arb(0)
            else:
                e = sum((ci*gi for ci, gi in zip(c, cross(48, d))), arb(0))
            totals[0] += b*e
            totals[1] += a*e
            moment_prefix[0] += arb(b)/d
            moment_prefix[1] += arb(a)/d
        if d in (24, 96, 384):
            R1, RH = drop-totals[0], eta_drop-totals[1]
            E1 = 1-PI*moment_prefix[0]/4
            EH = (2+arb(3).sqrt()).log()/arb(3).sqrt()-PI*moment_prefix[1]/4
            entry = {'D':d, 'R1': interval(R1), 'RH': interval(RH),
                     'R1_over_delta_drop': interval(R1/drop),
                     'RH_over_sqrt_delta_deps': interval(RH/hscale),
                     'R1_mean': interval(mean*E1), 'RH_mean': interval(mean*EH),
                     'R1_osc': interval(R1-mean*E1), 'RH_osc': interval(RH-mean*EH)}
            cuts.append(entry)
            diagnostic = next(t for t in diagnostics['cutoffs'] if t['D'] == d)
            diff1 = abs(R1-arb(diagnostic['R1_exact']))
            diffH = abs(RH-arb(diagnostic['RH_exact']))
            assert diff1 < arb('1e-11') and diffH < arb('1e-11')
            comparisons.append({'D':d, 'absolute_R1_difference': interval(diff1),
                                'absolute_RH_difference': interval(diffH),
                                'within_1e_minus_11':True})
            print('CERTIFIED', d, 'R1', str(R1), 'RH', str(RH), flush=True)
    report = {'status':'PASSED', 'kind':'rigorous Arb interval certificate',
              'bits':ctx.prec, 'python_flint':flint.__version__, 'grh_proved':False,
              'k':3, 'N':24, 'next_N':48, 'source_commit':'7afb737',
              'floating_projection_inputs_used':False,
              'delta_drop':interval(drop), 'eta_drop':interval(eta_drop),
              'eps_drop':interval(eps_drop), 'sqrt_delta_deps':interval(hscale),
              'mean_F':interval(mean), 'truncations':cuts, 'diagnostic_comparisons':comparisons,
              'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'elapsed_seconds':time.monotonic()-start}
    (HERE/'round4_k3_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
    print('ROUND4 INDEPENDENT INTERVAL AUDIT PASSED', report['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
