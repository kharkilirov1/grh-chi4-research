#!/usr/bin/env python3
"""Independent finite audit of primitive-denominator groups.

Exact Fraction controls and an exact finite G certificate are separated from
80-digit non-interval numerical integration. No all-D theorem is certified by
the finite sample and no bounded infinite subsequence is proved here.
"""
from __future__ import annotations

from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
import hashlib
import json
import sys

import mpmath as mp

mp.mp.dps = 80
ROOT = Path(__file__).resolve().parent
TOL = mp.mpf('1e-65')


def mobius_sieve(limit):
    mu = [1] * (limit + 1)
    mu[0] = 0
    primes = []
    composite = [False] * (limit + 1)
    for p in range(2, limit + 1):
        if not composite[p]:
            primes.append(p)
            for n in range(p, limit + 1, p):
                composite[n] = True
                mu[n] *= -1
            for n in range(p*p, limit + 1, p*p):
                mu[n] = 0
    return mu, primes


MU, PRIMES = mobius_sieve(100000)


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def S(n):
    return int(n % 4 in (1, 2))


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


def logvec(x):
    x = Q(x)
    z = {p: Q(e) for p, e in factors(x.numerator).items()}
    for p, e in factors(x.denominator).items():
        z[p] = z.get(p, Q(0)) - e
    return {p: v for p, v in z.items() if v}


def add(z, w, scale=Q(1)):
    for p, v in w.items():
        z[p] = z.get(p, Q(0)) + scale * v
        if not z[p]:
            del z[p]


def floorq(x):
    return x.numerator // x.denominator


def hv_vec(V, X):
    X = Q(X)
    z = {}
    for n in range(1, floorq(X) + 1):
        if MU[n] and gcd(n, V) == 1:
            add(z, logvec(X / n), Q(MU[n], n))
    return z


def evalvec(z):
    return mp.fsum(mp.mpf(v.numerator) / v.denominator * mp.log(p)
                   for p, v in sorted(z.items()))


def coefficient_vecs(D):
    original = {}
    groups = {}
    for n in range(1, D + 1, 2):
        if MU[n]:
            original[n] = {}
            add(original[n], logvec(Q(D, n)), Q(-2 * MU[n] * chi(n), n))
            groups[n] = {}
            add(groups[n], hv_vec(2*n, Q(D, n)), Q(-2 * MU[n] * chi(n), n))
    return original, groups


def sq(q, y):
    n = floorq(y) if isinstance(y, Q) else int(mp.floor(y))
    return sum(chi(k) for k in range(1, n + 1) if gcd(k, q) == 1)


def direct_value(original, t):
    z = {}
    for n, c in original.items():
        add(z, c, S(floorq(n*t)))
    return z


def grouped_value(groups, t):
    z = {}
    for q, c in groups.items():
        add(z, c, sq(q, q*t))
    return z


def exact_group_checks():
    jump_cases = point_cases = null_nonsquarefree = 0
    for D in (10, 24, 64):
        original, groups = coefficient_vecs(D)
        points = {Q(0), Q(1, D), Q(1, 4), Q(1, 3), Q(1), Q(3, 2), Q(4)}
        for q in range(1, D+1, 2):
            for a in range(1, 2*q, 2):
                if gcd(a, q) != 1:
                    continue
                t = Q(a, q)
                direct = {}
                for n, c in original.items():
                    k = n*t
                    if k.denominator == 1:
                        add(direct, c, chi(k.numerator))
                grouped = {}
                add(grouped, groups.get(q, {}), chi(a))
                assert direct == grouped, ('jump', D, a, q, direct, grouped)
                if not MU[q]:
                    assert not direct
                    null_nonsquarefree += 1
                jump_cases += 1
                if t <= Q(1, 3):
                    points.add(t)
        ordered = sorted(points)
        points.update((a+b)/2 for a, b in zip(ordered, ordered[1:]))
        for t in sorted(points):
            assert direct_value(original, t) == grouped_value(groups, t), ('value', D, str(t))
            point_cases += 1
    return {'jump_cases': jump_cases, 'point_cases': point_cases,
            'exact_zero_nonsquarefree_cases': null_nonsquarefree,
            'method': 'Exact rational vectors multiplying formal prime logarithms'}


def scalar_checks():
    cases = 0
    max_ratio = mp.mpf(0)
    for V in (1, 2, 6, 10, 30, 210):
        bound = 4 * mp.fprod(mp.mpf(p)/(p-1) for p in factors(V))
        for X in map(Q, ('1', '3/2', '2', '17/4', '10', '63/2', '100')):
            direct = hv_vec(V, X)
            smooth = {}
            for r in range(1, floorq(X)+1):
                if all(V % p == 0 for p in factors(r)):
                    add(smooth, hv_vec(1, X/r), Q(1, r))
            assert direct == smooth, ('smooth convolution', V, X)
            value = abs(evalvec(direct))
            assert value < bound
            max_ratio = max(max_ratio, value/bound)
            cases += 1
    return {'exact_smooth_convolution_cases': cases,
            'finite_scalar_bound_cases': cases,
            'max_value_to_bound_ratio': mp.nstr(max_ratio, 40)}


def fraction_text(x):
    return {'numerator': str(x.numerator), 'denominator': str(x.denominator)}


def G_certificate():
    # For p>1000 use every odd integer >=1001, not a prime distribution theorem.
    # log G_tail <= 8*(1001^-3/2 + 1001^-1/2) < 8016/31031 = r.
    # Since 0<r<1, exp(r) < 1/(1-r). All remaining work is rational.
    cutoff = 1000
    scale = 10**6
    product = Q(1)
    roots = []
    primes = [p for p in PRIMES if 3 <= p <= cutoff]
    trial_primes = [p for p in range(3, cutoff+1, 2)
                    if all(p % d for d in range(2, isqrt(p)+1))]
    assert primes == trial_primes
    for p in primes:
        k = isqrt(p * scale**2)
        assert k*k <= p*scale**2 < (k+1)**2
        assert k > scale
        theta_upper = Q(k*k, (k-scale)**2)
        factor_upper = 1 + (theta_upper - 1)/p
        product *= factor_upper
        roots.append([p, k])
    assert 31**2 < 1001
    exponent_upper = Q(8*1002, 31*1001)
    assert 0 < exponent_upper < 1
    tail_upper = 1/(1-exponent_upper)
    upper = product * tail_upper
    assert product < 7
    assert 7*tail_upper < 10
    assert upper < 10, 'Expected exact G<10 certificate failed'
    assert upper < Q(9365158, 10**6)
    return {'status':'EXACT_RATIONAL_CERTIFICATE_PASSED', 'odd_prime_cutoff':cutoff,
            'odd_prime_count':len(primes), 'sqrt_scale':scale, 'sqrt_lower_numerators':roots,
            'finite_product_upper':fraction_text(product),
            'finite_product_strictly_below_7':True,
            'tail_log_upper':fraction_text(exponent_upper),
            'tail_product_upper':fraction_text(tail_upper),
            'G_upper':fraction_text(upper),
            'simple_decimal_outer_bound':fraction_text(Q(9365158, 10**6)),
            'G_upper_decimal_diagnostic':mp.nstr(mp.mpf(upper.numerator)/upper.denominator,40),
            'asserted_simplified_strict_upper':10}, upper


def theta(q):
    return mp.fprod((1-1/mp.sqrt(p))**-2 for p in factors(q))


def full_K(q):
    period = 4*q
    value = mp.mpf(0)
    current = 0
    for j in range(1, period):
        if gcd(j, q) == 1:
            current += chi(j)
        if current:
            value += current*current*(mp.digamma(mp.mpf(j+1)/period)-mp.digamma(mp.mpf(j)/period))/period
    return value


def individual_checks():
    results = []
    beta = mp.pi/4
    for q in (1,3,5,7,11,15,21,35,105):
        exact_K = full_K(q)
        majorant = beta * mp.fprod((1+1/mp.sqrt(p))**2 for p in factors(q))
        assert exact_K <= majorant + TOL
        if q == 1:
            assert abs(exact_K-beta) < TOL
        D = 4*q + 1
        T = mp.log(D)
        H = evalvec(hv_vec(2*q, Q(D,q)))
        energy = H*H*exact_K/(q*T*T)
        upper = 64*beta*theta(q)/(q*T*T)
        assert energy < upper
        results.append({'q':q,'D':D,'K':mp.nstr(exact_K,45),
                        'K_majorant':mp.nstr(majorant,45),
                        'full_group_energy':mp.nstr(energy,45),
                        'full_group_majorant':mp.nstr(upper,45)})
    return results


def energy_checks(G_upper):
    GU = mp.mpf(G_upper.numerator)/G_upper.denominator
    results=[]
    for D in (10,24,64,100):
        original, groups = coefficient_vecs(D)
        T=mp.log(D)
        delta=mp.sqrt(mp.log(T))/(T*T)
        lo=Q(1,D)
        cuts={lo}
        for q in groups:
            for a in range(1, int(mp.floor(q*delta))+1, 2):
                v=Q(a,q)
                if gcd(a,q)==1 and v>lo and mp.mpf(v.numerator)/v.denominator<delta:
                    cuts.add(v)
        cuts=sorted(cuts)
        edges=[mp.mpf(v.numerator)/v.denominator for v in cuts]+[delta]
        dc={n:evalvec(c)/T for n,c in original.items()}
        gc={q:evalvec(c)/T for q,c in groups.items()}
        heights={}
        for q in groups:
            for r in groups:
                if q<r:
                    heights[(q,r)] = r//gcd(q,r)
        integral=mp.mpf(0)
        diagonal=mp.mpf(0)
        cross={h:mp.mpf(0) for h in set(heights.values())}
        for left,right in zip(edges,edges[1:]):
            assert right>left
            mid=(left+right)/2
            weight=(1/left-1/right)/4
            dval=mp.fsum(c*S(int(mp.floor(n*mid))) for n,c in dc.items())
            values={q:c*sq(q,q*mid) for q,c in gc.items()}
            assert abs(dval-mp.fsum(values.values()))<TOL
            integral += dval*dval*weight
            diagonal += mp.fsum(v*v for v in values.values())*weight
            for (q,r),height in heights.items():
                cross[height] += 2*values[q]*values[r]*weight
        assembled=diagonal+mp.fsum(cross.values())
        assert abs(integral-assembled)<TOL
        B=64*(mp.pi/4)*GU*(1+T/2)/(T*T)
        assert diagonal<=B
        cut_results=[]
        for R in (1,2,3,5,10):
            high=mp.fsum(v for h,v in cross.items() if h>R)
            low=mp.fsum(v for h,v in cross.items() if h<=R)
            assert abs((integral-high)-(diagonal+low))<TOL
            bound=B*min(R*R,1+GU*R)
            assert abs(integral-high)<=bound
            cut_results.append({'R':R,'high_cross':mp.nstr(high,45),
                                'diagonal_plus_low_cross':mp.nstr(diagonal+low,45),
                                'safe_bound_using_certified_G_upper':mp.nstr(bound,45)})
        results.append({'D':D,'T':mp.nstr(T,35),'delta':mp.nstr(delta,35),
                        'piece_intervals':len(edges)-1,'I_direct':mp.nstr(integral,45),
                        'group_diagonal':mp.nstr(diagonal,45),
                        'assembly_residual':mp.nstr(abs(integral-assembled),12),
                        'height_cutoffs':cut_results})
    return results


def exact_combinatorial_checks():
    pairs = 0
    qs=[q for q in range(1,257,2) if MU[q]]
    for q in qs:
        for r in qs:
            if q<r:
                g=gcd(q,r);u=q//g;v=r//g
                assert gcd(g,u)==gcd(g,v)==gcd(u,v)==1
                assert set(factors(q))==set(factors(g))|set(factors(u))
                pairs+=1
    degrees=[]
    for R in range(1,11):
        degree=max(sum(r!=q and max(q,r)//gcd(q,r)<=R for r in qs) for q in qs)
        assert degree<=R*(R-1)
        degrees.append({'R':R,'max_degree':degree,'bound':R*(R-1)})
    # Endpoint polynomial is positive iff 26/3 > 5*sqrt(3).
    assert 26**2 > 3**2*5**2*3
    counter=[]
    for D in (22027,100000):
        band=[q for q in range(D//2+1,3*D//4+1) if q%2 and MU[q]]
        assert 20*len(band)>D
        for q in band:
            assert 1<Q(2*q,D) and Q(8*q,3*D)<=2
        T=mp.log(D)
        amplitude=mp.fsum(2*mp.log(mp.mpf(D)/q)/(q*T) for q in band)
        guaranteed=2*mp.log(mp.mpf(4)/3)/(15*T)
        assert amplitude>=guaranteed
        counter.append({'D':D,'band_count':len(band),
                        'common_plateau_value':mp.nstr(amplitude,40),
                        'common_interval_energy':mp.nstr(D*amplitude*amplitude/32,40),
                        'proven_lower_bound':mp.nstr(D*mp.log(mp.mpf(4)/3)**2/(1800*T*T),40)})
    return {'squarefree_pair_cases':pairs,'graph_degree_checks':degrees,
            'rational_polynomial_endpoint':{'left':676,'right':675,'strict':True},
            'sign_removed_counterexample_controls':counter}


def main():
    certificate,G_upper=G_certificate()
    result={'status':'PASSED_FINITE_CONTROLS',
            'precision_dps':80,'numeric_tolerance':'1e-65',
            'original_user_archive_verified':False,
            'all_D_analytic_theorems_machine_verified':False,
            'infinite_bounded_subsequence_proved':False,
            'new_Lean_theorems':False,
            'high_precision_integrals_are_interval_certificates':False,
            'G_constant_has_exact_rational_certificate':True,
            'G_certificate':certificate,
            'exact_group_controls':exact_group_checks(),
            'scalar_controls':scalar_checks(),
            'individual_group_controls':individual_checks(),
            'energy_controls':energy_checks(G_upper),
            'combinatorial_controls':exact_combinatorial_checks()}
    result['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['expectations_sha256']=hashlib.sha256((ROOT/'EXPECTATIONS.md').read_bytes()).hexdigest()
    (ROOT/'groups_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':result['status'],
                      'G_upper':certificate['G_upper_decimal_diagnostic'],
                      'exact_group_controls':result['exact_group_controls'],
                      'energy_cutoffs':[x['D'] for x in result['energy_controls']],
                      'bounded_subsequence_proved':False},ensure_ascii=False))


if __name__=='__main__':
    main()
