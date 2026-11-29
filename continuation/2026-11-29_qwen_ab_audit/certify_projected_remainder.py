"""Arb certificate: sharp truncation's actual projected remainder at k=3.

Complete cotangent identity as in Lewis--Zagier, and the pinned project's
certify_counterexample.py. No floating projection coefficients are imported.
The new claims are R^1_(3,24) < -Delta_delta_3 and
abs(R^1_(3,96)) < 0.007 Delta_delta_3.
"""
from pathlib import Path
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


def interval(x):
    return {'arb':str(x), 'lower_rational':str(x.lower().fmpq()),
            'upper_rational':str(x.upper().fmpq())}


def main():
    start = time.monotonic()
    sol, delta = [], []
    for n in (24, 48):
        G = gram(n)
        ell = arb_mat(n, 1, [PI*i/(4*n) for i in range(1, n+1)])
        coeff = G.solve(ell, algorithm='precond')
        assert all(coeff[i,0].is_finite() for i in range(n))
        sol.append(coeff)
        delta.append(1-sum((ell[i,0]*coeff[i,0] for i in range(n)), arb(0)))
        print('Certified Gram solve', n, 'seconds', time.monotonic()-start, flush=True)
    drop = delta[0]-delta[1]
    assert drop > 0
    c = [sol[1][i,0]-(sol[0][i//2,0] if i % 2 else 0) for i in range(48)]
    total = arb(0)
    cuts, pairings = [], []
    for d in range(1, 97):
        b = mobius(d)*((0,1,0,-1)[d % 4])
        if b:
            if 24 % d == 0:
                e = arb(0)  # exact orthogonality: G_(1/d) belongs to coarse space
            else:
                e = sum((ci*gi for ci,gi in zip(c,cross(48,d))), arb(0))
            total += b*e
            pairings.append({'d':d,'b':b,'e':interval(e)})
        if d in (24,96):
            rem = drop-total
            if d == 24:
                assert rem < -drop
                assertion = 'R1_3_24 < -Delta_delta_3; no theta<1 can bound its absolute relative size'
            else:
                assert abs(rem) < arb(7)/1000*drop
                assertion = 'abs(R1_3_96) < 0.007 Delta_delta_3'
            cuts.append({'D':d,'sum_b_e':interval(total),'R1':interval(rem),
                         'R1_over_delta_drop':interval(rem/drop),'assertion':assertion,'passed':True})
            print('CERTIFIED',d,str(rem/drop),'seconds',time.monotonic()-start,flush=True)
    report = {'status':'PASSED', 'kind':'rigorous Arb interval certificate', 'grh_proved':False,
              'k':3,'N':24,'next_N':48,'bits':ctx.prec,'python_flint':flint.__version__,
              'source_commit':'c2953c03b03303b6caee1dc19a72105824107bdf',
              'floating_projection_inputs_used':False,
              'delta_24':interval(delta[0]),'delta_48':interval(delta[1]),'delta_drop':interval(drop),
              'truncations':cuts,'pairings':pairings,
              'method':'Complete finite rational-phase cotangent Gram identity; certified preconditioned Arb solve',
              'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'elapsed_seconds':time.monotonic()-start}
    (HERE/'projected_remainder_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ['status','delta_drop','truncations','elapsed_seconds']},indent=2),flush=True)


if __name__ == '__main__':
    main()
