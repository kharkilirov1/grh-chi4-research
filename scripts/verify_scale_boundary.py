#!/usr/bin/env python3
"""Verify the scale-boundary audit and optionally reproduce all three programs.

Source-only mode uses the standard library: complete manifest/provenance,
exact rational certificate checks, selected independent Decimal calculations
and exact log-vector identities. Full mode removes every copied output JSON
before fresh execution, including periodic residual intervals and coherent countermodel certificates.
No mode formalizes an all-D theorem or proves the bounded-subsequence target.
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
PACKAGE = 'continuation/2026-11-29_scale_boundary_audit'
PROGRAMS = (
    ('frequency', 'check_frequency.py', 'frequency_checks.json'),
    ('energy', 'check_energy.py', 'energy_checks.json'),
    ('bridge', 'check_bridge.py', 'bridge_checks.json'),
)
getcontext().prec = 100


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def num(value):
    require(not isinstance(value, bool), 'Boolean used as a number')
    result = Decimal(str(value))
    require(result.is_finite(), 'Nonfinite number')
    return result


def dec(q):
    q = Fraction(q)
    return Decimal(q.numerator)/q.denominator


def close(a, b, label, tolerance='1e-60'):
    require(abs(num(a)-num(b)) <= num(tolerance), 'Numerical mismatch: '+label)


def rows(values, keys, expected, label):
    keys = (keys,) if isinstance(keys, str) else keys
    indexed = {tuple(row[k] for k in keys): row for row in values}
    expected = {(x,) for x in expected} if len(keys) == 1 else set(expected)
    require(len(indexed) == len(values) and set(indexed) == expected,
            'Missing or duplicate cases: '+label)
    return indexed


def read_json(path):
    def unique(pairs):
        answer = {}
        for k, v in pairs:
            require(k not in answer, 'Duplicate JSON key: '+k)
            answer[k] = v
        return answer
    def reject(value):
        raise ValueError('Nonfinite JSON constant: '+value)
    result = json.loads(Path(path).read_text(encoding='utf-8'), object_pairs_hook=unique,
                        parse_constant=reject)
    def check_tree(value):
        if isinstance(value, dict):
            for item in value.values(): check_tree(item)
        elif isinstance(value, list):
            for item in value: check_tree(item)
        elif isinstance(value, float):
            require(math.isfinite(value), 'Nonfinite JSON float')
    check_tree(result)
    return result


def check_manifest():
    directory = ROOT/PACKAGE
    manifest = directory/'SHA256SUMS.txt'
    require(manifest.is_file(), 'Missing package manifest')
    checked = {}
    for path in directory.rglob('*'):
        require(not path.is_symlink(), 'Package symlink is not accepted')
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected, relative = line.split('  ', 1)
        name = PurePosixPath(relative)
        require(re.fullmatch('[0-9a-f]{64}', expected) is not None, 'Malformed hash')
        require(not name.is_absolute() and '..' not in name.parts and '\\' not in relative,
                'Unsafe manifest path')
        path = (directory/relative).resolve()
        require(directory.resolve() in path.parents and relative not in checked
                and relative != 'SHA256SUMS.txt', 'Repeated or escaping manifest path')
        require(path.is_file() and digest(path) == expected, 'Hash mismatch: '+relative)
        checked[relative] = expected
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
              if p.is_file() and p != manifest and '__pycache__' not in p.parts}
    require(actual == set(checked), 'Manifest does not cover every package file')
    expected_artifacts = set()
    for subdir, script, output in PROGRAMS:
        for file in (script, output, 'EXPECTATIONS.md', 'REPORT_RU.md'):
            require(subdir+'/'+file in checked, 'Missing source/output: '+file)
        expected_artifacts.update(name for name in checked if name.startswith(subdir+'/'))
    provenance = read_json(directory/'PUBLICATION_PROVENANCE.json')
    require(provenance.get('original_user_archive_verified') is False,
            'Original archive verification must not be claimed')
    for flag in ('infinite_bounded_subsequence_proved','infinite_bounded_subsequence_verified',
                 'all_D_analytical_theorems_machine_verified','all_D_analytic_theorems_machine_verified',
                 'bounded_phase_zero_subsequence_proved','phase_zero_increment_bound_proved',
                 'countermodels_refute_original_target','new_lean_declarations','new_lean_theorems_verified'):
        if flag in provenance:
            require(provenance[flag] is False, 'Unsupported provenance claim: '+flag)
    imported = provenance['imported_independent_audit_artifacts']
    require(len(imported) == 12, 'Expected four frozen artifacts per independent audit')
    seen = set()
    for item in imported:
        name = item['published_file']
        require(name in expected_artifacts and name not in seen, 'Invalid artifact provenance')
        require(item['published_sha256'] == checked[name]
                and re.fullmatch('[0-9a-f]{64}', item['original_sha256']) is not None,
                'Invalid provenance hash: '+name)
        require(item['original_sha256'] == item['published_sha256']
                and not item['adaptations'], 'Frozen audit artifact changed during import: '+name)
        seen.add(name)
    require(seen == expected_artifacts, 'Incomplete provenance coverage')
    return {'package': PACKAGE, 'files': len(checked), 'imported_artifacts': len(imported),
            'manifest_sha256': digest(manifest), 'status': 'PASSED'}


def source_hashes(report, location, script):
    require(report['script_sha256'] == digest(location/script)
            and report['expectations_sha256'] == digest(location/'EXPECTATIONS.md'),
            'Output provenance mismatch: '+script)


def false_flags(report, fields):
    for name in fields:
        require(report[name] is False, 'Unsupported theorem or archive claim: '+name)


F = Fraction


@lru_cache(None)
def factors(n):
    result = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        result[n] = 1
    return result


def mu(n):
    fs = factors(n)
    return 0 if any(e > 1 for e in fs.values()) else (-1)**len(fs)


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def wave(t):
    return 1-2*int(math.floor(t) % 4 in (1, 2))


def logvec(x):
    x = F(x)
    answer = {p:F(e) for p,e in factors(x.numerator).items()}
    for p,e in factors(x.denominator).items():
        answer[p] = answer.get(p,F())-e
    return {p:v for p,v in answer.items() if v}


def lin(*terms):
    answer = {}
    for scalar,vector in terms:
        for key,value in vector.items():
            answer[key] = answer.get(key,F())+scalar*value
    return {key:value for key,value in answer.items() if value}


def product(v,w):
    answer = {}
    for p,a in v.items():
        for q,b in w.items():
            key = tuple(sorted((p,q)))
            answer[key] = answer.get(key,F())+a*b
    return {key:value for key,value in answer.items() if value}


@lru_cache(None)
def ln(n):
    return Decimal(n).ln()


def eval_poly(vector):
    result = Decimal(0)
    for key,value in vector.items():
        logs = ln(key) if isinstance(key,int) else ln(key[0])*ln(key[1])
        result += dec(value)*logs
    return result


def divisors(n):
    return [d for d in range(1,n+1) if n % d == 0]


def bvec(D,k):
    return lin(*[(mu(n),logvec(F(D,n))) for n in divisors(k) if n <= D])


def Hvec(V,X):
    X = F(X)
    return lin(*[(F(mu(n),n),logvec(X/n)) for n in range(1,math.floor(X)+1)
                 if mu(n) and math.gcd(n,V) == 1])


def pvec(D,t,center=False):
    return lin(*[(F(mu(n)*chi(n),n)*(wave(n*t)-(1 if center else 0)),
                  logvec(F(D,n))) for n in range(1,D+1) if mu(n)*chi(n)])


def gram(m,n):
    return F(chi(m*n)*math.gcd(m,n)**2,m*n)


def direct_gram(m,n):
    points = {F(),F(4)}
    for k in (m,n):
        points.update(F(j,k) for j in range(1,4*k,2))
    points = sorted(points)
    return sum(((y-x)*wave(m*(x+y)/2)*wave(n*(x+y)/2)/4
                for x,y in zip(points,points[1:])),F())


def qrecord(record):
    require(set(record) == {'numerator','denominator'},'Malformed rational record')
    numerator,denominator = int(record['numerator']),int(record['denominator'])
    require(str(numerator) == record['numerator'] and str(denominator) == record['denominator']
            and denominator > 0,'Noncanonical rational integer')
    value = F(numerator,denominator)
    require(value.numerator == numerator and value.denominator == denominator,
            'Unreduced rational record')
    return value


def rational_interval(record):
    require(set(record) == {'lower','upper'},'Malformed rational interval')
    lo,hi = qrecord(record['lower']),qrecord(record['upper'])
    require(lo <= hi,'Reversed rational interval')
    return lo,hi


def fixed_interval(record):
    require(set(record) == {'lo_integer','hi_integer','binary_denominator_exponent'},
            'Malformed fixed-point interval')
    require(record['binary_denominator_exponent'] == 192,'Unexpected fixed-point precision')
    lo,hi = int(record['lo_integer']),int(record['hi_integer'])
    require(str(lo) == record['lo_integer'] and str(hi) == record['hi_integer'] and lo <= hi,
            'Malformed fixed-point endpoints')
    return F(lo,2**192),F(hi,2**192)


def contains_decimal(interval,value,label):
    lo,hi = interval
    value = num(value)
    # This is an independent numerical consistency check, not an interval proof.
    require(dec(lo)-Decimal('1e-90') <= value <= dec(hi)+Decimal('1e-90'),
            'Independent Decimal reference leaves recorded enclosure: '+label)
    require(dec(hi-lo) < Decimal('1e-50'), 'Unexpectedly wide certificate: '+label)


def iadd(a,b):
    return a[0]+b[0],a[1]+b[1]


def ineg(a):
    return -a[1],-a[0]


def isub(a,b):
    return iadd(a,ineg(b))


def imul(a,b):
    points = [x*y for x in a for y in b]
    return min(points),max(points)


def iscale(a,value):
    return imul(a,(F(value),F(value)))


def idiv(a,b):
    require(not b[0] <= 0 <= b[1], 'Interval division through zero')
    return imul(a,(1/b[1],1/b[0]))


def isquare(a):
    return (F() if a[0] <= 0 <= a[1] else min(a[0]**2,a[1]**2),
            max(a[0]**2,a[1]**2))


def atan_interval(n,terms):
    partial = F()
    power = F(1,n)
    for j in range(terms):
        partial += (-1)**j*power/(2*j+1)
        power /= n*n
    following = (-1)**terms*power/(2*terms+1)
    return min(partial,partial+following),max(partial,partial+following)


@lru_cache(None)
def constants():
    pi = isub(iscale(atan_interval(5,85),16),iscale(atan_interval(239,30),4))
    logsum = sum((F(2,(2*j+1)*3**(2*j+1)) for j in range(90)),F())
    logtwo = logsum,logsum+F(9,4*181*3**181)
    scale = 10**70
    root = math.isqrt(2*scale**2)
    sqrttwo = F(root,scale),F(root+1,scale)
    require(sqrttwo[0]**2 <= 2 < sqrttwo[1]**2 and 3 < pi[0] <= pi[1] < F(22,7)
            and 0 < logtwo[0] <= logtwo[1] < F(7,10), 'Rational constant envelope failed')
    return {'pi':pi,'log2':logtwo,'sqrt2':sqrttwo}


def selected_frequency_controls():
    count = {'arithmetic_identities':0,'low_frequencies':0,'period_gram':0}
    for D in (2,3,5,10,20):
        for k in range(2,81):
            fs = factors(k)
            lambdavec = {next(iter(fs)):F(1)} if len(fs) == 1 else {}
            rhs = lin((1,lambdavec),*[(mu(n),logvec(F(n,D))) for n in divisors(k) if n > D])
            require(bvec(D,k) == rhs, 'Independent omitted-divisor identity')
            require(bvec(D,k) == bvec(D,math.prod(fs)), 'Independent radical identity')
            count['arithmetic_identities'] += 2
        for k in range(1,D+1):
            difference = lin((1,bvec(2*D,k)),(-1,bvec(D,k)))
            require(difference == (logvec(2) if k == 1 else {}),'Independent low residual frequency')
            count['low_frequencies'] += 1
        for k in range(2*D+1,3*D,2):
            require(lin((1,bvec(D,k)),(-1,bvec(2*D,k))) == lin((mu(k),logvec(2))),
                    'Independent dyadic overlap identity')
            count['arithmetic_identities'] += 1
        for n in range(D//3+1,D):
            if D > 3 and math.gcd(n,6) == 1:
                require(lin((chi(3*n),bvec(D,3*n))) ==
                        lin((mu(n)*chi(n),logvec(F(3*n,D)))), 'Independent one-scale extraction')
                count['arithmetic_identities'] += 1
    for m in range(1,12,2):
        for n in range(1,12,2):
            require(direct_gram(m,n) == gram(m,n),'Independent rational periodic Gram integral')
            count['period_gram'] += 1
    return count


def check_frequency(report,location):
    require(report['status'] == 'PASSED_FINITE_CONTROLS' and report['fixed_point_bits'] == 192,
            'Frequency metadata changed')
    false_flags(report,('original_user_archive_verified','all_D_analytical_theorems_machine_verified',
        'infinite_bounded_subsequence_proved','new_lean_theorems_verified',
        'smooth_pairing_diagnostics_are_interval_certificates'))
    source_hashes(report,location,'check_frequency.py')
    counts = {'omitted_divisor':11233,'radical_invariance':11233,'odd_first_window':1152,
              'dyadic_overlap':576,'one_scale_3n':249,'scale_low_frequencies':3525,
              'integrated_coefficients':846,'direct_periodic_gram':121}
    require(report['exact_counts'] == counts,'Frequency recorded coverage changed')
    pi = dec(sum(constants()['pi'],F())/2)
    hcases = rows(report['H_periodic_interval_checks'],'X',
                  ['1','2','5/2','3','5','10','20','40','80','160'],'H periodic intervals')
    for (key,),row in hcases.items():
        X = F(key)
        ns = [n for n in range(1,math.floor(X)+1,2) if mu(n)]
        rational_norm = sum((F(mu(m)*mu(n)*math.gcd(m,n)**2,m*m*n*n)
                            for m in ns for n in ns),F())
        require(F(row['rational_H_norm_squared']) == rational_norm,'H exact Gram sum changed')
        error,bound = fixed_interval(row['error_norm']),fixed_interval(row['bound'])
        contains_decimal(error,dec(rational_norm)-8/pi**2,'H error '+key)
        require(bound[0] <= 11/X <= bound[1] and 0 <= error[0] < error[1] < bound[0],
                'H interval does not certify its bound')
    expected = [(D,E) for D in (2,3,5,10,20,40,80) for E in (D+1,2*D,3*D)]
    for (D,E),row in rows(report['scale_remainder_interval_checks'],('D','E'),expected,
                           'scale remainder intervals').items():
        ns = [n for n in range(1,E+1,2) if mu(n)]
        coeff = {n:Decimal(mu(n)*chi(n))/n*(ln(E)-ln(max(D,n))) for n in ns}
        square = sum((coeff[m]*coeff[n]*dec(gram(m,n)) for m in ns for n in ns),Decimal(0))
        h = ln(E)-ln(D)
        norm,bound = fixed_interval(row['norm']),fixed_interval(row['bound'])
        reference = square-8*h*h/pi**2
        reference_bound = Decimal(44)/D*(1-(Decimal(D)/E).sqrt())**2
        contains_decimal(norm,reference,'scale norm')
        contains_decimal(bound,reference_bound,'scale bound')
        require(0 <= norm[0] < norm[1] < bound[0],'Scale interval does not certify bound')
    for (D,),row in rows(report['smooth_pairing_diagnostics'],'D',[5,10,20],'smooth pairings').items():
        left = Decimal(0)
        for k in range(1,3*D):
            z = 2*(Decimal(k)/D-2)
            if abs(z) < 1:
                left += chi(k)*eval_poly(bvec(D,k))*(-1/(1-z*z)).exp()
        close(row['left'],left,'smooth finite Fourier pairing','1e-65')
        close(row['right'],left,'smooth integral pairing','1e-65')
        require(0 <= num(row['absolute_residual']) < Decimal('1e-65'),'Smooth diagnostic residual')
    packet = report['generic_packet_constant_certificate']
    false_flags(packet,('original_arithmetic_counterexample',))
    root_iv = fixed_interval(packet['sqrt_half'])
    energy_iv = fixed_interval(packet['energy_coefficient'])
    require(root_iv[0]**2 <= F(1,2) <= root_iv[1]**2,'Packet square-root envelope')
    contains_decimal(energy_iv,(1-Decimal('0.5').sqrt())**2/8,'packet energy constant')
    require(F(packet['strict_lower_bound']) == F(1,128) < energy_iv[0], 'Packet lower constant')
    zero = report['zero_at_origin_packet_constant_certificate']
    false_flags(zero,('original_arithmetic_counterexample',))
    require(F(zero['sqrt_two_upper']) == F(23,16) and zero['integer_comparison'] == [512,529]
            and F(23,16)**2 > 2 and F(zero['sine_pi_over_8_lower']) == F(3,8)
            and F(zero['energy_coefficient_lower']) == F(9,512), 'Zero-origin packet constants')
    selected = selected_frequency_controls()
    return {'recorded_exact_cases':sum(counts.values()),'periodic_H_intervals':len(hcases),
            'scale_remainder_intervals':len(expected),'smooth_high_precision_diagnostics':3,
            'independent_exact_controls':selected,
            'scope':'Exact selected log-vector and Gram identities; stored rational bounds and independent Decimal consistency; finite scope only'}


@lru_cache(None)
def weighted_coeffs(D):
    return [(n,lin((F(mu(n)*chi(n),n),logvec(F(D,n)))))
            for n in range(1,D) if mu(n)*chi(n)]


def centered_poly(D,t):
    return lin(*[(wave(n*t)-1,vector) for n,vector in weighted_coeffs(D)])


def jump_points(maxD,lo,hi):
    points = {lo,hi}
    for n in range(1,maxD+1,2):
        if mu(n):
            points.update(F(k,n) for k in range(1,math.floor(hi*n)+1,2) if lo < F(k,n) < hi)
    return sorted(points)


def polynomial_energy(D,lo,hi):
    points = jump_points(D,lo,hi)
    answer = {}
    for x,y in zip(points,points[1:]):
        value = centered_poly(D,(x+y)/2)
        answer = lin((1,answer),((1/x-1/y)/4,product(value,value)))
    return answer


def new_band_poly(D,double=False):
    answer = {}
    coeff = [(n,v) for n,v in weighted_coeffs(2*D) if n > D]
    if double:
        for n,v in coeff:
            for m,w in coeff:
                answer = lin((1,answer),(min(n,m)-D,product(v,w)))
    else:
        for u in range(D,2*D):
            total = lin(*[(1,v) for n,v in coeff if n > u])
            answer = lin((1,answer),(1,product(total,total)))
    return answer


def selected_energy_controls():
    counts = {'new_band_polynomial':0,'phase_zero_balance_polynomial':0,'odd_reduced_counts':0}
    for D in (2,3,5,10,16,31):
        require(new_band_poly(D) == new_band_poly(D,True),'Independent exact new-band identity')
        counts['new_band_polynomial'] += 1
    for D in (4,6,10,16):
        oldb,newb = F(1,2),F(1,3)
        mixed = {}
        points = jump_points(2*D,F(1,D),newb)
        for x,y in zip(points,points[1:]):
            t = (x+y)/2
            old = centered_poly(D,t)
            increment = lin((1,centered_poly(2*D,t)),(-1,old))
            weight = 1/x-1/y
            mixed = lin((1,mixed),(weight/2,product(old,increment)),
                        (weight/4,product(increment,increment)))
        rhs = lin((1,polynomial_energy(D,F(1,D),oldb)),
                  (-1,polynomial_energy(D,newb,oldb)),(1,new_band_poly(D)),(1,mixed))
        require(polynomial_energy(2*D,F(1,2*D),newb) == rhs,'Independent exact centered balance')
        counts['phase_zero_balance_polynomial'] += 1
    for v in range(1,100,2):
        observed = sum(1 for u in range(1,v,2) if 2*u > v)
        require(observed == (v-1)//4 and 4*observed <= v,'Independent odd reduced-pair count')
        counts['odd_reduced_counts'] += 1
    return counts


def check_energy(report,location):
    require(report['status'] == 'PASSED_FINITE_CONTROLS' and report['precision_dps'] == 70
            and report['numeric_tolerance'] == '1e-55'
            and report['exact_arithmetic'] == 'Fraction coefficients of log-prime monomials, degree two',
            'Energy metadata changed')
    false_flags(report,('all_D_analytical_theorems_machine_verified','infinite_bounded_subsequence_proved',
        'phase_zero_increment_bound_proved','original_user_archive_verified','new_lean_theorems_verified',
        'high_precision_diagnostics_are_interval_certificates'))
    source_hashes(report,location,'check_energy.py')
    require((report['exact_new_band_two_route_cases'],report['exact_phase_zero_balance_cases'],
             report['exact_odd_reduced_count_cases']) == (31,24,1001),'Energy exact coverage changed')
    checks = {
        'log2_below_7_over_10':sum((F(7,10)**j/math.factorial(j) for j in range(5)),F()) > 2,
        'sqrt11_below_10_over_3':F(10,3)**2 > 11,
        'sqrt2_minus_1_below_29_over_70':F(99,70)**2 > 2,
        'sqrt2_above_7_over_5':F(7,5)**2 < 2,
        'increment_average_below_8':F(949,336)**2 < 8,
        'exp10_above_20000':sum((F(10**j,math.factorial(j)) for j in range(15)),F()) > 20000,
        'squarefree_density_above_one_third':F(13,36)-F(1,160)-F(1,20000) > F(1,3),
        'square_root_count_cutoff':20000 > 3*80**2,
        'positive_frequency_constant':F(4,9*28*3) == F(1,189),
        'error_rate_remainder_below_two_thirds':F(7,6)*F(7,10)**2+F(7,80) < F(2,3),
        'delta_endpoint':F(12,5)/10000 < F(1,4096),
        'log10_below_12_over_5':sum((F(12,5)**j/math.factorial(j) for j in range(7)),F()) > 10,
    }
    require(all(checks.values()) and report['rational_constants'] == checks,
            'Independent exact energy constants failed')
    h = ln(2)
    pairs = [(D,R) for D in (2,3,4,8,16,31,64,100) for R in (1,2,3,5,10,20,50)]
    low = rows(report['low_height_cases'],('D','R'),pairs,'low-height energy inventory')
    for D in (2,3,4,8,16,31,64,100):
        coeff = {n:Decimal(mu(n)*chi(n))/n*(ln(2*D)-ln(n))
                 for n in range(D+1,2*D+1) if mu(n)*chi(n)}
        by_height = {}
        for n in coeff:
            for m in coeff:
                height = max(n,m)//math.gcd(n,m)
                by_height[height] = by_height.get(height,Decimal(0)) + coeff[n]*coeff[m]*(min(n,m)-D)
        for R in (1,2,3,5,10,20,50):
            row = low[D,R]
            actual = abs(sum((value for height,value in by_height.items() if height <= R),Decimal(0)))
            bound = h**3+h**2*R/4
            close(row['abs_low_height'],actual,'low-height exact-coefficient diagnostic','1e-50')
            close(row['improved_bound'],bound,'low-height bound','1e-50')
            require(0 <= num(row['abs_low_height']) <= num(row['improved_bound']), 'Low-height budget')
    accumulation = rows(report['accumulation_checks'],('D0','N'),
                        [(D0,N) for D0 in (22027,65536) for N in (1,2,4,8,16,64,256)],
                        'accumulation inventory')
    for (D0,N),row in accumulation.items():
        T0 = ln(D0)
        TN = T0+N*h
        Ls = [T0+(n+1)*h for n in range(N)]
        flat = sum((h**3+h**2*int(L)/4 for L in Ls),Decimal(0))/TN**2
        fade = sum((h**3+h**2*int(L/L.ln())/4 for L in Ls),Decimal(0))/TN**2
        flat_bound = h/8+9*h*h/(8*TN)
        fade_bound = h/(4*TN.ln())+Decimal(2)/(3*TN)
        for key,value in (('linear_cutoff_budget',flat),('linear_cutoff_bound',flat_bound),
                          ('vanishing_cutoff_budget',fade),('explicit_vanishing_bound',fade_bound)):
            close(row[key],value,key,'1e-50')
        require(flat <= flat_bound and fade < fade_bound,'Accumulated finite budget failed')
    sf = bytearray(b'\x01')*300001
    for d in range(2,math.isqrt(300000)+1):
        square = d*d
        sf[square::square] = b'\x00'*(300000//square)
    for (D,),row in rows(report['squarefree_counts'],'D',[22027,100000],'squarefree inventories').items():
        count = sum(sf[k] for k in range(2*D+1,3*D,2))
        require(row['odd_squarefree_count'] == count and row['three_times_count_exceeds_D'] is True
                and 3*count > D,'Independent finite squarefree count')
    selected = selected_energy_controls()
    return {'recorded_new_band_cases':31,'recorded_balance_cases':24,'rational_constants':len(checks),
            'low_height_diagnostics':len(low),'accumulation_diagnostics':len(accumulation),
            'independent_squarefree_counts':2,'independent_exact_controls':selected,
            'scope':'Exact selected quadratic identities and rational constants; Decimal checks of recorded finite budgets; no phase-zero increment bound'}


def period_inner(a,b):
    return sum((x*y*gram(m,n) for m,x in a.items() for n,y in b.items()),F())


def phase_quadratic(a,b,D):
    left,right = F(1,2*D),F(3,2*D)
    points = {left,right}
    for n in set(a)|set(b):
        for k in range(max(1,math.floor(n*left)),math.ceil(n*right)+1):
            point = F(k,n)
            if k % 2 and left < point < right:
                points.add(point)
    points = sorted(points)
    aa=ab=bb=F()
    for x,y in zip(points,points[1:]):
        t = (x+y)/2
        va = sum((c*(wave(n*t)-1) for n,c in a.items()),F())
        vb = sum((c*(wave(n*t)-1) for n,c in b.items()),F())
        weight = (1/x-1/y)/4
        aa += weight*va*va
        ab += weight*va*vb
        bb += weight*vb*vb
    return aa,ab,bb


def selected_bridge_controls():
    counts = {'group_increment':0,'triangular_second_difference':0,'denominator_telescope':0}
    for D in (5,10,20):
        for t in (F(),F(1,2*D),F(1,D),F(2,3),F(1),F(4,3)):
            terms = []
            for q in range(1,2*D+1,2):
                if mu(q):
                    multiplier = sum(mu(d)*chi(d)*(wave(d*t)-1) for d in divisors(q))
                    terms.append((F(multiplier,q),lin((1,Hvec(2*q,F(2*D,q))),
                                                      (-1,Hvec(2*q,F(D,q))))))
            increment = lin((1,pvec(2*D,t,True)),(-1,pvec(D,t,True)))
            require(increment == lin(*terms),'Independent centered denominator-group increment')
            counts['group_increment'] += 1
            second = lin((1,pvec(4*D,t)),(-2,pvec(2*D,t)),(1,pvec(D,t)))
            tent = lin(*[(F(mu(n)*chi(n)*wave(n*t),n),
                          logvec(F(n,D) if n <= 2*D else F(4*D,n)))
                         for n in range(D+1,4*D+1) if mu(n)*chi(n)])
            require(second == tent,'Independent triangular second difference')
            counts['triangular_second_difference'] += 1
        for q in (1,3,5,7):
            accumulated = lin(*[(1,Hvec(2*q,F(2**(j+1)*D,q))) for j in range(4)],
                              *[(-1,Hvec(2*q,F(2**j*D,q))) for j in range(4)])
            require(accumulated == lin((1,Hvec(2*q,F(16*D,q))),(-1,Hvec(2*q,F(D,q)))),
                    'Independent denominator telescope')
            counts['denominator_telescope'] += 1
    return counts


def check_bridge(report,location):
    require(report['status'] == 'PASSED_EXACT_FINITE_CONTROLS'
            and report['arithmetic'] == 'Fraction log-vectors and exact outward rational intervals',
            'Bridge metadata changed')
    false_flags(report,('countermodels_preserve_original_coefficients','countermodels_refute_original_target',
        'original_user_archive_verified','all_D_analytic_theorems_machine_verified',
        'bounded_phase_zero_subsequence_proved','new_lean_theorems_verified'))
    source_hashes(report,location,'check_bridge.py')
    expected_counts = {'group_increment_log_vectors':413,'triangular_second_difference_log_vectors':413,
        'low_residual_frequency_log_vectors':222,'centered_scale_telescope_log_vectors':413,
        'fixed_denominator_telescope_log_vectors':364,'countermodel_period_gram_bounds':11,
        'countermodel_low_frequency_cases':428,'countermodel_plateau_cases':66,
        'countermodel_band_energy_cases':11,'countermodel_interval_cases':22,
        'drift_sum_cases':45,'coherent_countermodel_steps':6}
    require(report['counts'] == expected_counts,'Bridge exact coverage changed')
    exact = constants()
    require(set(report['constant_enclosures']) == set(exact),'Bridge constant inventory')
    for key,value in exact.items():
        require(rational_interval(report['constant_enclosures'][key]) == value,
                'Rational constant reconstruction failed: '+key)
    pi,logtwo,sqrttwo = exact['pi'],exact['log2'],exact['sqrt2']
    cases = rows(report['countermodel_certificates'],'D',[4,5,8,10,15,24,30,40,64,100,128],
                 'scoped countermodel cases')
    for (D,),row in cases.items():
        Q = {n:F(1,D) for n in range(D+1,2*D+1) if n % 2}
        H = {n:F(mu(n)*chi(n),n) for n in range(1,2*D+1) if mu(n)*chi(n)}
        plateau = sum(Q.values(),F())
        qnorm = period_inner(Q,Q)
        band = plateau*plateau*D/3
        require(qrecord(row['Q_period_energy']) == qnorm <= F(44,D)
                and qrecord(row['Q_plateau']) == plateau
                and qrecord(row['Q_band_energy']) == band >= F(D,48),'Exact packet invariants')
        aa,ab,bb = phase_quadratic(H,Q,D)
        require(aa >= 0 and bb >= band and aa*bb >= ab*ab,'Packet phase Gram positivity')
        pa,pb = period_inner(H,H),period_inner(H,Q)
        highpart = isub((pa,pa),idiv((F(8),F(8)),isquare(pi)))
        threshold = iscale(isub((F(3,2),F(3,2)),sqrttwo),F(44,D))
        require(rational_interval(row['mock_remainder_threshold']) == threshold,'Exact remainder threshold')
        require(set(row['mock_remainder_intervals']) == {'-1','1'}
                and set(row['mock_phase_energy_intervals']) == {'-1','1'},'Both packet signs required')
        energies = {}
        for sign in (-1,1):
            residual = iadd(iadd(imul(isquare(logtwo),highpart),iscale(logtwo,F(sign,16)*pb)),
                            (qnorm/1024,qnorm/1024))
            energy = iadd(iadd(iscale(isquare(logtwo),aa),iscale(logtwo,F(sign,16)*ab)),
                          (bb/1024,bb/1024))
            require(rational_interval(row['mock_remainder_intervals'][str(sign)]) == residual
                    and 0 <= residual[0] <= residual[1] < threshold[0],
                    'Exact signed remainder certificate')
            require(rational_interval(row['mock_phase_energy_intervals'][str(sign)]) == energy
                    and energy[0] >= 0,'Exact signed phase-energy certificate')
            energies[sign] = energy
        chosen = max(energies,key=lambda sign:energies[sign][0])
        require(row['selected_sign'] == chosen and energies[chosen][0] >= F(D,49152)
                and qrecord(row['required_linear_lower']) == F(D,49152),'Selected packet lower bound')
        close(row['selected_energy_lower_decimal'],dec(energies[chosen][0]),
              'human-readable lower endpoint','1e-26')
    coherent = rows(report['coherent_countermodel_certificates'],('old_D','new_D'),
                    [(D,2*D) for D in (4,8,16,32,64,128)],'coherent countermodel chain')
    D = 4
    previous_a = {n:F(2*mu(n)*chi(n),n) for n in range(1,D+1) if mu(n)*chi(n)}
    previous_b = {}
    for step in range(6):
        H = {n:F(mu(n)*chi(n),n) for n in range(1,2*D+1) if mu(n)*chi(n)}
        Q = {n:F(1,D) for n in range(D+1,2*D+1) if n % 2}
        next_a = {n:previous_a.get(n,F())+H.get(n,F()) for n in set(previous_a)|set(H)}
        candidates = {}
        for sign in (-1,1):
            next_b = {n:previous_b.get(n,F())+F(sign,32)*Q.get(n,F())
                      for n in set(previous_b)|set(Q)}
            aa,ab,bb = phase_quadratic(next_a,next_b,D)
            energy = iadd(iadd(iscale(isquare(logtwo),aa),iscale(logtwo,2*ab)),(bb,bb))
            candidates[sign] = next_b,energy
        chosen = max(candidates,key=lambda sign:candidates[sign][1][0])
        next_b,energy = candidates[chosen]
        row = coherent[D,2*D]
        require(row['selected_sign'] == chosen and energy[0] >= F(D,49152)
                and rational_interval(row['unnormalized_endpoint_energy']) == energy
                and qrecord(row['required_linear_lower']) == F(D,49152)
                and [qrecord(x) for x in row['test_window']] == [F(1,2*D),F(3,2*D)],
                'Coherent multi-scale certificate does not reconstruct')
        previous_a,previous_b = next_a,next_b
        D *= 2
    selected = selected_bridge_controls()
    return {'recorded_exact_cases':sum(expected_counts.values()),'rational_constant_enclosures':3,
            'independently_reconstructed_one_step_certificates':len(cases),
            'independently_reconstructed_coherent_steps':len(coherent),
            'independent_exact_controls':selected,
            'scope':'Exact rational certificate reconstruction and selected arithmetic bridges; countermodels do not preserve original coefficients and do not refute the target'}


VALIDATORS = {'frequency':check_frequency,'energy':check_energy,'bridge':check_bridge}


def compare_reports(a,b,path):
    if a == b:
        return
    require(type(a) is type(b),'JSON type changed: '+path)
    if isinstance(a,dict):
        require(a.keys() == b.keys(),'JSON keys changed: '+path)
        for key in a:
            compare_reports(a[key],b[key],path+'/'+key)
    elif isinstance(a,list):
        require(len(a) == len(b),'JSON list length changed: '+path)
        for i,(x,y) in enumerate(zip(a,b)):
            compare_reports(x,y,path+'/'+str(i))
    elif isinstance(a,str) and (path.startswith('energy/low_height_cases/')
          or path.startswith('energy/accumulation_checks/')
          or path.startswith('frequency/smooth_pairing_diagnostics/')):
        try:
            x,y = Decimal(a),Decimal(b)
        except Exception:
            require(a == b,'Exact text changed: '+path)
        else:
            tolerance = Decimal('1e-50') if path.startswith('energy/') else Decimal('1e-65')
            require(x.is_finite() and y.is_finite() and abs(x-y) <= tolerance*(1+abs(y)),
                    'Fresh numerical mismatch: '+path)
    else:
        require(a == b,'Exact output changed: '+path)


def package_hashes(directory):
    return {p.relative_to(directory).as_posix():digest(p) for p in directory.rglob('*')
            if p.is_file() and '__pycache__' not in p.parts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--output',default='verification/latest_scale_boundary')
    args = parser.parse_args()
    output = (ROOT/args.output).resolve()
    if (ROOT/'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True,exist_ok=True)
    report = {'started_utc':datetime.now(timezone.utc).isoformat(),
        'all_D_analytical_theorems_machine_verified':False,'infinite_bounded_subsequence_verified':False,
        'phase_zero_increment_bound_proved':False,'new_lean_theorems_verified':False,
        'original_user_archive_verified':False,'countermodels_refute_original_target':False,
        'source_checks':[],'fresh_checks':[],
        'scope':'Complete package integrity, selected exact arithmetic and reconstructed finite certificates; no infinite target proof'}
    try:
        report['package'] = check_manifest()
        original_hashes = package_hashes(ROOT/PACKAGE)
        saved = {}
        for subdir,script,filename in PROGRAMS:
            location = ROOT/PACKAGE/subdir
            data = read_json(location/filename)
            saved[subdir] = data
            details = VALIDATORS[subdir](data,location)
            report['source_checks'].append({'subdir':subdir,'status':'PASSED',**details})
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_calculations'] = 'not_run'
        else:
            work = output/'work'
            require(not work.exists(),'Choose a fresh output directory; previous receipts are preserved')
            target = work/PACKAGE
            shutil.copytree(ROOT/PACKAGE,target,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
            names = {subdir+'/'+filename for subdir,_,filename in PROGRAMS}
            copied_hashes = package_hashes(target)
            require(copied_hashes == original_hashes,'Copied package differs before execution')
            all_names = set(copied_hashes)
            inputs = {name:sha for name,sha in copied_hashes.items() if name not in names}
            for name in names:
                (target/name).unlink()
                require(not (target/name).exists(),'Copied output not removed')
            report['copied_outputs_removed_before_recomputation'] = len(names)
            env = os.environ.copy()
            env['PYTHONUTF8'] = '1'
            env['PYTHONDONTWRITEBYTECODE'] = '1'
            for subdir,script,filename in PROGRAMS:
                location = target/subdir
                fresh_path = location/filename
                require(not fresh_path.exists(),'Output appeared before its calculation')
                log = output/(Path(script).stem+'.log')
                with log.open('w',encoding='utf-8') as stream:
                    proc = subprocess.run([sys.executable,str(location/script)],cwd=location,env=env,
                        stdout=stream,stderr=subprocess.STDOUT,timeout=600,check=False)
                require(proc.returncode == 0 and fresh_path.is_file(),'Fresh calculation failed: '+str(log))
                fresh = read_json(fresh_path)
                details = VALIDATORS[subdir](fresh,location)
                compare_reports(saved[subdir],fresh,subdir)
                report['fresh_checks'].append({'subdir':subdir,'status':'PASSED',
                    'fresh_report':fresh_path.relative_to(ROOT).as_posix(),
                    'fresh_report_sha256':digest(fresh_path),**details})
                print('PASSED',subdir+'/'+script,flush=True)
            for name,sha in inputs.items():
                require((target/name).is_file() and digest(target/name) == sha,'Copied input changed: '+name)
            require(set(package_hashes(target)) == all_names,'Fresh programs created unexpected files')
            require(package_hashes(ROOT/PACKAGE) == original_hashes,'Original package changed during recomputation')
            check_manifest()
            report.update(copied_inputs_unchanged=True,original_package_unchanged=True,
                fresh_frequency_interval_certificates_recomputed=True,
                fresh_quadratic_balance_controls_recomputed=True,
                fresh_coherent_countermodel_certificates_recomputed=True,status='PASSED')
    except Exception as error:
        report['status'] = 'FAILED'
        report['error'] = str(error)
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2),flush=True)
    return int(report['status'] == 'FAILED')


if __name__ == '__main__':
    raise SystemExit(main())
