#!/usr/bin/env python3
"""Verify local-energy round 2, then optionally reproduce its three programs.

Source-only mode uses the standard library: complete manifest/provenance,
exact rational comparisons, selected independent Decimal kernel sums and
operator profiles, and exact finite arithmetic. Full mode removes every copied
JSON before fresh isolated execution, including both Arb routes for k0.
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
PACKAGE = 'continuation/2026-11-29_local_energy_round2_audit'
PROGRAMS = (
    ('window', 'check_window_and_pair.py', 'window_pair_checks.json'),
    ('primes', 'check_prime_ratios.py', 'prime_ratio_checks.json'),
    ('operator', 'check_operator.py', 'operator_checks.json'),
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


def floating(a, b, label):
    require(abs(num(a)-num(b)) <= Decimal('2e-11')*(1+abs(num(b))),
            'Binary64 mismatch: '+label)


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
        for file in (script, output, 'EXPECTATIONS.md'):
            require(subdir+'/'+file in checked, 'Missing source/output: '+file)
        expected_artifacts.update(name for name in checked if name.startswith(subdir+'/'))
    provenance = read_json(directory/'PUBLICATION_PROVENANCE.json')
    imported = provenance['imported_independent_audit_artifacts']
    require(len(imported) == 12, 'Expected four frozen artifacts per independent audit')
    seen = set()
    for item in imported:
        name = item['published_file']
        require(name in expected_artifacts and name not in seen, 'Invalid artifact provenance')
        require(item['published_sha256'] == checked[name]
                and re.fullmatch('[0-9a-f]{64}', item['original_sha256']) is not None,
                'Invalid provenance hash: '+name)
        if name.endswith(('.py', '.json')) or name.endswith('/EXPECTATIONS.md'):
            require(item['original_sha256'] == item['published_sha256']
                    and not item['adaptations'], 'Executable/data/expectations were changed during import')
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


def atan(x):
    term, total, k = x, x, 1
    while True:
        term *= -x*x
        change = term/(2*k+1)
        total += change
        if abs(change) < Decimal('1e-105'): return total
        k += 1


PI = 16*atan(Decimal(1)/5)-4*atan(Decimal(1)/239)
BETA = PI/4


def sincos(x):
    s = st = x
    c = ct = Decimal(1)
    k = 1
    while True:
        st *= -x*x/((2*k)*(2*k+1))
        ct *= -x*x/((2*k-1)*(2*k))
        s += st; c += ct
        if max(abs(st), abs(ct)) < Decimal('1e-100'): return s, c
        k += 1


def chi(n):
    return 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0


def step(n):
    return int(n % 4 in (1, 2))


@lru_cache(None)
def gamma(m, n):
    """Independent Decimal/Taylor evaluation of a complete finite jump formula."""
    g = math.gcd(m,n)
    if g > 1: return gamma(m//g,n//g)/g
    L = 4*m*n
    total = Decimal(0)
    for k in range(1,L//2):
        jump = step(k//m)*step(k//n)-step((k-1)//m)*step((k-1)//n)
        if jump:
            # cot(pi*k/L)=tan(pi/2-pi*k/L); no numerical tail of the kernel.
            s,c = sincos(PI*(Decimal(1)/2-Decimal(k)/L))
            total += jump*s/c
    return PI*total/L


@lru_cache(None)
def sieve():
    maximum = 10000
    mu = [1]*(maximum+1); mu[0] = 0
    prime = bytearray(b'\1')*(maximum+1); prime[0:2] = b'\0\0'
    ps = []
    for p in range(2,maximum+1):
        if prime[p]:
            ps.append(p)
            for n in range(p,maximum+1,p): mu[n] = -mu[n]
            for n in range(p*p,maximum+1,p): prime[n] = 0
            for n in range(p*p,maximum+1,p*p): mu[n] = 0
    return mu,ps


@lru_cache(None)
def factors(n):
    answer = {}
    for p in sieve()[1]:
        if p*p > n: break
        while n % p == 0:
            answer[p] = answer.get(p,0)+1
            n //= p
    if n > 1: answer[n] = answer.get(n,0)+1
    return answer


@lru_cache(None)
def ln(n):
    return Decimal(n).ln()


@lru_cache(None)
def powers(cutoff):
    answer = []
    for p in sieve()[1]:
        if p == 2: continue
        if p > cutoff: break
        n,exponent = p,1
        while n <= cutoff:
            answer.append((n,p,exponent)); n *= p; exponent += 1
    return sorted(answer)


def ball_interval(text):
    match = re.fullmatch(r'\[\s*([^ ]+)\s+\+/-\s+([^ ]+)\s*\]',text)
    require(match is not None, 'Malformed displayed Arb interval')
    center,radius = map(Fraction,match.groups())
    require(radius >= 0, 'Negative interval radius')
    return center-radius,center+radius


def overlap(a,b,label):
    require(max(a[0],b[0]) <= min(a[1],b[1]), 'Disjoint interval routes: '+label)


def window_parameters(D):
    """Check explicit parameters/budgets; the full program recomputes the sums."""
    T = math.log(D); X = T*T/math.sqrt(math.log(T)); H = math.exp((4*T+2*math.log(T))/5)
    main = (T-math.log(X))**3/(3*math.pi*T*T)
    return {'T':T,'X':X,'H':H,'H_over_D':H/D,
            'terminal_analytic_majorant_float64':((H+1)**5-1)/(80*T*T*(D-H)**4),
            'local_diagonal_leading_float64':main,
            'local_diagonal_analytic_budget_float64':X/(X-1)+(math.pi/4)*(4.5+6/T)/math.sqrt(X),
            'phase_strip_analytic_budget_float64':H/(2*D*(D-H))+3*H/(2*T*(D-H))+16*H/(D*T)+48*H/(D*T*T),
            'phase_strip_coarse_budget_float64':24*(H/D)/T}


def check_window(report, location):
    require(report['status'] == 'PASSED', 'Window program failed')
    false_flags(report,('paper_all_D_bounds_formalized','full_target_proved','original_user_archive_verified'))
    source_hashes(report,location,'check_window_and_pair.py')
    def expsum(x,n): return sum((x**k/math.factorial(k) for k in range(n+1)),Fraction())
    expected = {
        'exp10_lower':(expsum(Fraction(10),20),'>',Fraction(20000)),
        'endpoint_ratio':(Fraction(1,200),'<',Fraction(7,20)**5),
        'endpoint_energy':(Fraction(101,100)**5/(80*Fraction(13,20)**4),'<',Fraction(3,40)),
        'exp12over5_lower':(expsum(Fraction(12,5),8),'>',Fraction(10)),
        'X_at_10':(Fraction(12,5),'<',Fraction(25,16)**2),
        'diagonal_error':(Fraction(64,63)+Fraction(51,80),'<',Fraction(2)),
        'phase_strip_constant':(Fraction(1552,65),'<',Fraction(24)),
        'two_prime_divisor_bound':(Fraction(259,216)+Fraction(9,256),'<',Fraction(2)),
        'C2_sign_rational':(Fraction(1,8)*(Fraction(2,323)+Fraction(4,45)),'=',Fraction(691,58140)),
    }
    got = rows(report['rational_certificates'],'name',expected,'rational constants')
    for name,(left,sign,right) in expected.items():
        row = got[(name,)]
        require(Fraction(row['left']) == left and Fraction(row['right']) == right
                and row['relation'] == sign and row['passed'] is True,'Rational certificate changed')
        require(left < right if sign == '<' else left > right if sign == '>' else left == right,
                'False rational comparison')
    for j in range(1401):
        h = Fraction(j,7)
        for parity in (0,1):
            require(sum(k for k in range(202) if k < h and k%2 == parity) <= (h+1)**2/4,
                    'Parity certificate failed')
    require(report['exact_parity_cases'] == 2802, 'Parity grid changed')
    mu,ps = sieve()
    count = 0; minimum = Decimal('Infinity'); maximum = Decimal(0)
    convolution = [0]*5001
    for d in range(1,5001):
        for n in range(d,5001,d): convolution[n] += mu[d]
    require(convolution[1] == 1 and not any(convolution[2:]), 'Mobius convolution failed')
    for n in range(1,5001):
        count += int(n%2 and mu[n] != 0)
        err = abs(count-4*Decimal(n)/PI**2); root = Decimal(n).sqrt()
        minimum = min(minimum,Decimal('1.5')*root-err); maximum = max(maximum,err/root)
    ar = report['arithmetic_controls']
    require(ar['exact_mobius_convolution_cases'] == ar['odd_squarefree_cases'] == 5000
            and minimum > 0,'Arithmetic coverage changed')
    close(ar['minimum_margin_diagnostic'],minimum,'squarefree margin','1e-38')
    close(ar['max_error_over_sqrtx_diagnostic'],maximum,'squarefree normalized error','1e-38')
    for (P,), row in rows(report['two_prime_checks'],'P',(5,7,11,17),'two-prime layer').items():
        primes = [p for p in ps if 2 < p <= P]
        require(row['odd_primes'] == primes,'Two-prime grid changed')
        norm = sum((chi(p)*chi(q)*Decimal(p*q)/((p+1)*(q+1))*gamma(p,q)
                    for p in primes for q in primes),Decimal(0))
        div = sum((2*chi(p)*chi(q)*Decimal(p*q)/((p+1)*(q+1))*gamma(1,p*q)/PI**2
                   for i,p in enumerate(primes) for q in primes[i+1:]),Decimal(0))
        val = sum((2*chi(p)*chi(q)*Decimal(p*q)/((p+1)*(q+1))*(gamma(1,p*q)+gamma(p,q))/PI**2
                   for i,p in enumerate(primes) for q in primes[i+1:]),Decimal(0))
        via = norm/PI**2-sum((Decimal(p)/(p+1)**2 for p in primes),Decimal(0))/(4*PI)+div
        for key,value in [('direct',val),('via_norm',via),('H_norm_squared',norm),('C_div',div)]:
            close(row[key],value,'two-prime '+key)
        require(abs(div) < 2 and 0 <= num(row['identity_residual']) < Decimal('1e-60')
                and 0 <= num(row['kernel_route_max_residual']) < Decimal('1e-60'),'Two-prime residual failed')
    cert = report['C2_5_arb_certificate']
    require(cert['bits'] == 192 and cert['threshold'] == '-691/58140'
            and cert['digamma_below_threshold'] is True and cert['cot_below_threshold'] is True
            and cert['overlap'] is True,'C2 interval metadata changed')
    routes = [ball_interval(cert[k]) for k in ('digamma_route','cot_route')]
    for interval in routes:
        require(interval[1] < -Fraction(691,58140),'C2 displayed interval has wrong sign')
        v = -5*(gamma(1,15)+gamma(3,5))/(4*PI**2)
        require(dec(interval[0])-Decimal('1e-70') <= v <= dec(interval[1])+Decimal('1e-70'),
                'C2 interval conflicts with independent Decimal reconstruction')
    overlap(*routes,'C2')
    for (D,),row in rows(report['window_diagonal_diagnostics'],'D',(22027,100000,1000000),'large windows').items():
        expected = window_parameters(D)
        for key,value in expected.items(): floating(row[key],value,'window '+str(D)+' '+key)
        floating(row['local_diagonal_residual_float64'],
                 num(row['local_diagonal_float64'])-num(row['local_diagonal_leading_float64']),
                 'window residual consistency')
        require(0 <= num(row['terminal_energy_float64']) < num(row['terminal_analytic_majorant_float64']) < Decimal(3)/40,
                'Terminal budget failed')
        require(abs(num(row['local_diagonal_residual_float64'])) < num(row['local_diagonal_analytic_budget_float64']) < 2,
                'Local diagonal budget failed')
        require(0 < num(row['phase_strip_analytic_budget_float64']) < num(row['phase_strip_coarse_budget_float64']),
                'Phase-strip budget failed')
    return {'rational_constants':9,'parity_cases':2802,'mobius_cases':5000,'squarefree_cases':5000,
            'two_prime_cutoffs':[5,7,11,17],'large_window_parameter_cutoffs':[22027,100000,1000000],
            'C2_finite_interval_sign_checked':True,'scope':'Finite controls and recorded interval consistency, not an all-D proof'}


def certificate_interval(item):
    lower,upper = Fraction(item['lower_rational']),Fraction(item['upper_rational'])
    require(lower < upper and item['relative_accuracy_bits'] >= 100,'Wide or invalid Arb interval')
    display = ball_interval(item['ball'])
    overlap((lower,upper),display,'rational/displayed Arb endpoints')
    # Decimal ball rendering is outward; enclosing both representations also
    # avoids demanding exact distributivity of separately rounded endpoints.
    return min(lower,display[0]),max(upper,display[1])


def check_primes(report, location):
    require(report['status'] == 'PASSED' and report['diagnostic_dps'] == 80,'Prime metadata changed')
    false_flags(report,('infinite_prime_ratio_asymptotic_machine_verified','bounded_original_energy_subsequence_proved',
                        'received_original_report_or_zip'))
    source_hashes(report,location,'check_prime_ratios.py')
    mu,ps = sieve(); primes = [p for p in ps if 2 < p <= 1000]
    kernel_grid = list(range(1,102,2))+[127,199,997,1009]
    independent_kernels = {1,3,5,11,101,997}
    for (k,),row in rows(report['kernel_checks'],'k',kernel_grid,'kernel checks').items():
        d = num(row['d_k'])
        if k in independent_kernels:
            value = gamma(1,k)
            close(row['gamma'],value,'Gamma(1,k)')
            close(d,chi(k)*(value-PI/(8*k)),'positive kernel correction')
        require(0 < d < Decimal(9)/(8*k*k) and 0 <= num(row['period_residual']) < Decimal('1e-65'),
                'Kernel correction/residual failed')
    density_grid = {(p,x) for p in (3,5,7,11,23,97,997) for x in (1,3,10,100,1000,10000)}
    for (p,x),row in rows(report['density_checks'],('p','x'),density_grid,'prime-excluded density').items():
        ce,he = num(row['count_error']),num(row['harmonic_error'])
        if (p,x) in {(3,1),(97,1000),(997,10000)}:
            ns = [n for n in range(1,x+1,2) if n%p and mu[n]]
            harmonic = sum((Fraction(1,n) for n in ns),Fraction())
            rho = 4*Decimal(p)/(PI**2*(p+1))
            close(ce,abs(len(ns)-rho*x),'count error')
            close(he,abs(dec(harmonic)-rho*ln(x)),'harmonic error')
        require(ce <= 6*Decimal(x).sqrt() and he <= 13,'Density bound failed')
    pair_count = 0
    for (D,),row in rows(report['finite_contributions'],'D',(10,30,100,400,1000),'prime contributions').items():
        T = ln(D); chosen = [p for p in primes if p <= D]
        require(row['prime_count'] == len(chosen),'Prime pair count changed')
        pair_rows = rows(row['pairs'],'p',chosen,'individual prime pairs')
        computed = {}
        for (p,),item in pair_rows.items():
            value,bound = num(item['value']),num(item['one_prime_bound'])
            if D in (10,100):
                G = gamma(1,p); rho = 4*Decimal(p)/(PI**2*(p+1)); h = ln(p)
                actual = -2*chi(p)*G*sum((Decimal(mu[d]**2)/d*(T-ln(d))*(T-ln(d)-h)/T**2
                             for d in range(1,D//p+1,2) if d%p),Decimal(0))
                kp = -Decimal(2)/3*chi(p)*rho*G
                for key,expected in [('value',actual),('one_prime_error',abs(actual-kp*T)),
                                     ('one_prime_bound',G*(rho*h+26))]:
                    close(item[key],expected,'individual prime '+key)
            require(0 <= num(item['weight_residual']) < Decimal('1e-60')
                    and 0 <= num(item['one_prime_error']) <= bound,
                    'Individual prime estimate failed')
            computed[p] = value; pair_count += 1
        total = sum(computed.values(),Decimal(0)); close(row['P_pr'],total,'complete finite prime family')
        for (P,),tail in rows(row['tails'],'P',(3,7,31,101),'prime tails').items():
            value = sum((v for p,v in computed.items() if p>P),Decimal(0))
            bound = (T+1)*(10/ln(P)+Decimal(13)/(4*P))
            close(tail['tail'],value,'signed prime tail'); close(tail['bound'],bound,'prime tail budget')
            require(abs(value) <= bound,'Prime tail exceeded budget')
    require(pair_count == 280 and Fraction(report['exact_final_error_coefficient']) == Fraction(3121,32) < 100,
            'Final prime-error certificate changed')
    cert = report['infinite_constant_certificate']
    require(cert['prime_cutoff'] == 1000 and cert['odd_prime_count'] == len(primes) == 167
            and cert['precision_bits'] == 128 and cert['python_flint_version'] == '0.9.0','k0 certificate coverage changed')
    for key in ('reported_outer_decimal_bounds_verified','all_167_independent_kernel_balls_overlap',
                'finite_transcendental_operations_interval_certified','infinite_tail_bound_proved_analytically_not_by_code'):
        require(cert[key] is True,'Missing interval scope/evidence: '+key)
    require(cert['whole_norm_bounded_subsequence_certified'] is False,'Unsupported full norm certificate')
    centers = [certificate_interval(cert[k]) for k in ('center_cot','center_period')]
    tail = certificate_interval(cert['analytic_tail_majorant'])
    overlap(*centers,'k0 center routes')
    require(0 < tail[0] < tail[1] < Fraction('0.000347259372540610'),'Invalid infinite-tail numeric bound')
    tail_value = (Decimal(1)/2000+Decimal(1)/1001)/(4*PI)+Decimal(9)/(4000*PI**2)
    require(dec(tail[0])-Decimal('1e-70') <= tail_value <= dec(tail[1])+Decimal('1e-70'),
            'Arb tail conflicts with explicit formula')
    lower,upper = Fraction(cert['L_pr_lower_rational']),Fraction(cert['L_pr_upper_rational'])
    klo,khi = Fraction(cert['k0_lower_rational']),Fraction(cert['k0_upper_rational'])
    safe_lower,safe_upper = centers[0][0]-tail[1],centers[0][1]+tail[1]
    require(Fraction(17,10000) < safe_lower < safe_upper < Fraction(1,400)
            and Fraction(17,7500) < 4*safe_lower/3 < 4*safe_upper/3 < Fraction(1,300),
            'Outward rational reconstruction fails the strict coefficient bounds')
    close(dec(lower),dec(safe_lower),'recorded lower/outward reconstruction','1e-35')
    close(dec(upper),dec(safe_upper),'recorded upper/outward reconstruction','1e-35')
    require(Fraction(17,10000) < lower < upper < Fraction(1,400)
            and Fraction(17,7500) < klo < khi < Fraction(1,300),
            'Strict coefficient bounds failed')
    close(dec(klo),4*dec(lower)/3,'k0 lower scaling','1e-35')
    close(dec(khi),4*dec(upper)/3,'k0 upper scaling','1e-35')
    require(cert['strict_L_pr_bounds'] == ['17/10000','1/400']
            and cert['strict_k0_bounds'] == ['17/7500','1/300'],'Stated strict bounds changed')
    close(cert['L_pr_lower_decimal'],dec(lower),'lower decimal rendering','1e-25')
    close(cert['L_pr_upper_decimal'],dec(upper),'upper decimal rendering','1e-25')
    return {'recorded_kernel_cases':55,'independent_kernel_cases':sorted(independent_kernels),
            'recorded_density_cases':42,'independent_density_cases':3,
            'recorded_prime_pair_cases':pair_count,'independent_prime_pair_cases':27,'signed_tail_cases':20,
            'prime_cutoffs':[10,30,100,400,1000],'k0_odd_primes':167,'k0_bits':128,
            'rational_outer_bounds_checked':True,'scope':'Recorded Arb endpoints, explicit tail formula and selected Decimal controls; full mode regenerates both 167-prime Arb routes'}


def add_form(result, p, value):
    result[p] = result.get(p,Fraction())+value
    if not result[p]: del result[p]


def add_log(result, x, coefficient):
    x = Fraction(x)
    for p,e in factors(x.numerator).items(): add_form(result,p,coefficient*e)
    for p,e in factors(x.denominator).items(): add_form(result,p,-coefficient*e)


@lru_cache(None)
def exact_operator_controls():
    mu,_ = sieve()
    for n in range(1,10001):
        for twist in (False,True):
            left,right = {},{}
            for p,e in factors(n).items():
                add_form(left,p,Fraction(mu[n]*e*(chi(n) if twist else 1)))
                m = 1
                for _ in range(e):
                    m *= p; d = n//m
                    add_form(right,p,Fraction(-mu[d]*(chi(d)*chi(m) if twist else 1)))
            require(left == right,'Formal Mobius log-convolution failed')
    U = [Fraction()]
    for n in range(1,257): U.append(U[-1]+Fraction(mu[n]*chi(n),n))
    points = [Fraction(n) for n in range(1,257)]+[Fraction(2*n+1,2) for n in range(1,65)]
    for x in points:
        n = math.floor(x); left,right = {},{}
        add_log(left,x,U[n])
        for m,p,_ in powers(n): add_form(left,p,Fraction(chi(m),m)*U[math.floor(x/m)])
        for k in range(1,n): add_log(right,Fraction(k+1,k),U[k])
        add_log(right,x/n,U[n])
        require(left == right,'Exact delay equation failed')
    for n in range(1,257):
        a,b = {},{}
        for m,p,_ in powers(n): add_form(a,p,Fraction(chi(m),m))
        for m in range(2,n+1):
            fac = factors(m)
            if len(fac) == 1: add_form(b,next(iter(fac)),Fraction(chi(m),m))
        require(a == b,'P1=Q finite identity failed')
    return True


@lru_cache(None)
def ideal_profile(T):
    cutoff = int(Decimal(T).exp()); previous = Decimal(0)
    ao = even = plus = minus = mult = maxerror = maxnegative = Decimal(0)
    jumps = powers(cutoff)
    for endpoint,n,p,e in [(ln(n),n,p,e) for n,p,e in jumps]+[(Decimal(T),0,0,0)]:
        length = endpoint-previous; start = previous-ao+2*even
        plus += ao**2*length
        minus += length*(start**2+start*length+length**2/3)
        mult += length*(previous**2+previous*length+length**2/3)
        for s in (previous,endpoint):
            maxerror = max(maxerror,abs(ao-s)); maxnegative = max(maxnegative,abs(s-ao+2*even))
        previous = endpoint
        if n:
            ao += ln(p)/n
            if e%2 == 0: even += ln(p)/n
    return {'cutoff':cutoff,'prime_power_jumps':len(jumps),'max_abs_Ao_minus_s':maxerror,
            'positive_profile_test_ratio':(plus/T).sqrt(),
            'improved_analytical_lower_bound':(Decimal(max(T-3,0))**3/(3*T)).sqrt(),
            'negative_profile_residual_max':maxnegative,'negative_profile_residual_L2':minus.sqrt(),
            'M_test_norm':Decimal(T)*(Decimal(T)/3).sqrt(),
            'M_to_negative_residual_ratio':Decimal(T)*(Decimal(T)/3).sqrt()/minus.sqrt()}


def check_operator(report, location):
    require(report['status'] == 'PASSED_FINITE_CONTROLS' and report['precision_dps'] == 80
            and num(report['tolerance']) == Decimal('1e-65'),'Operator metadata changed')
    false_flags(report,('diagnostics_are_interval_certificates','all_T_operator_theorems_machine_verified',
                        'target_bounded_subsequence_proved','new_lean_theorems'))
    source_hashes(report,location,'check_operator.py')
    require(report['convolution_checks']['plain_cases'] == report['convolution_checks']['twisted_cases'] == 10000,
            'Convolution coverage changed')
    require(report['delay_checks']['integer_node_cases'] == 256 and report['delay_checks']['half_integer_cases'] == 64
            and report['delay_checks']['P_one_equals_Q_cases'] == 256,'Delay coverage changed')
    exact_operator_controls()
    constants = {'F_constant_44_over_9_less_than_5': Fraction(44,9) < 5,
                 'linked_constant_80_over_9_less_than_9': Fraction(80,9) < 9,
                 'negative_constant_28_over_3_less_than_10': Fraction(28,3) < 10}
    require(report['exact_constant_checks'] == constants,'Operator rational constants changed')
    points = [Fraction(n) for n in (1,2,3,5,10,11,30,100,400,1000,10000)]
    points += [Fraction(2*n+1,2) for n in (1,2,3,5,10,30,100)]
    mu,_ = sieve(); L = 4/PI
    for (xs,),row in rows(report['scalar_checks'],'x',[str(x) for x in points],'operator scalar grid').items():
        x = Fraction(xs); n = math.floor(x); s = dec(x).ln()
        U = sum((Fraction(mu[k]*chi(k),k) for k in range(1,n+1)),Fraction())
        Q = sum((Decimal(chi(m))*ln(p)/m for m,p,_ in powers(n)),Decimal(0))
        integral = sum((Decimal(mu[k]*chi(k))/k*(s-ln(k)) for k in range(1,n+1)),Decimal(0))
        F = integral-L*s; forcing = F-L*Q
        for key,value in [('U',dec(U)),('Q',Q),('F',F),('linked_forcing',forcing)]: close(row[key],value,'operator scalar '+key)
        require(0 <= dec(U) <= 2*L and abs(Q) < 3 and abs(F) < 5 and abs(forcing) < 9
                and 0 <= num(row['integral_vs_direct_residual']) < Decimal('1e-65'),'Scalar bound failed')
    for (T,),row in rows(report['ideal_profile_checks'],'T',(4,6,8,10,12),'ideal profiles').items():
        require(row['actual_simultaneous_frequency_constructed'] is False,'Ideal phase mistaken for actual xi')
        require(row['cutoff'] == int(Decimal(T).exp()),'Profile cutoff changed')
        if T in (4,8):
            for key,value in ideal_profile(T).items():
                if isinstance(value,int): require(row[key] == value,'Profile grid changed')
                else: close(row[key],value,'ideal profile '+key)
        require(num(row['max_abs_Ao_minus_s']) <= 3 and num(row['negative_profile_residual_max']) < 10
                and num(row['positive_profile_test_ratio']) >= num(row['improved_analytical_lower_bound'])
                and num(row['negative_profile_residual_L2']) < 10*Decimal(T).sqrt()
                and 0 <= num(row['normalization_residual']) < Decimal('1e-65'),'Ideal profile estimate failed')
    return {'exact_convolutions':20000,'exact_delay_cases':320,'P1_Q_cases':256,'scalar_cases':18,
            'recorded_ideal_profile_T':[4,6,8,10,12],'independent_ideal_profile_T':[4,8],
            'scope':'Exact finite equations and selected ideal-phase profiles; no simultaneous frequency constructed and no all-T proof by code'}


VALIDATORS = {'window':check_window,'primes':check_primes,'operator':check_operator}


def compare_reports(a,b,path=''):
    """Compare fresh/stored data, permitting honest platform rounding changes."""
    if path.endswith('/python_version'): return
    require(type(a) is type(b),'JSON type changed: '+path)
    if isinstance(a,dict):
        require(a.keys() == b.keys(),'JSON fields changed: '+path)
        for key in a: compare_reports(a[key],b[key],path+'/'+key)
    elif isinstance(a,list):
        require(len(a) == len(b),'JSON list length changed: '+path)
        for i,(x,y) in enumerate(zip(a,b)): compare_reports(x,y,path+'/'+str(i))
    elif isinstance(a,float): floating(a,b,path)
    elif isinstance(a,str):
        if a.startswith('[') and ' +/- ' in a:
            overlap(ball_interval(a),ball_interval(b),path)
        elif path.endswith(('_lower_rational','_upper_rational','/lower_rational','/upper_rational')):
            close(dec(Fraction(a)),dec(Fraction(b)),path,'1e-30')
        else:
            try:
                x,y = Decimal(a),Decimal(b)
            except Exception:
                require(a == b,'Text/exact fraction changed: '+path)
            else:
                close(x,y,path,'1e-60' if not path.endswith(('_lower_decimal','_upper_decimal')) else '1e-25')
    else: require(a == b,'Exact metadata changed: '+path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--output',default='verification/latest_local_energy_round2')
    args = parser.parse_args()
    output = (ROOT/args.output).resolve()
    if (ROOT/'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True,exist_ok=True)
    report = {'started_utc':datetime.now(timezone.utc).isoformat(),
              'all_D_analytical_theorems_machine_verified':False,'infinite_bounded_subsequence_verified':False,
              'new_lean_theorems_verified':False,'original_user_archive_verified':False,
              'source_checks':[],'fresh_checks':[],
              'scope':'Package integrity, exact finite arithmetic, interval consistency and named fresh calculations'}
    try:
        report['package'] = check_manifest()
        saved = {}
        for subdir,script,filename in PROGRAMS:
            location = ROOT/PACKAGE/subdir
            data = read_json(location/filename); saved[subdir] = data
            details = VALIDATORS[subdir](data,location)
            report['source_checks'].append({'subdir':subdir,'status':'PASSED',**details})
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'; report['fresh_calculations'] = 'not_run'
        else:
            work = output/'work'
            require(not work.exists(),'Choose a fresh output directory; previous receipts are preserved')
            target = work/PACKAGE
            shutil.copytree(ROOT/PACKAGE,target,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
            names = {subdir+'/'+filename for subdir,_,filename in PROGRAMS}
            all_names = {p.relative_to(target).as_posix() for p in target.rglob('*') if p.is_file()}
            inputs = {name:digest(target/name) for name in all_names-names}
            for name in names:
                (target/name).unlink(); require(not (target/name).exists(),'Copied output not removed')
            report['copied_outputs_removed_before_recomputation'] = len(names)
            env = os.environ.copy(); env['PYTHONUTF8']='1'; env['PYTHONDONTWRITEBYTECODE']='1'
            for subdir,script,filename in PROGRAMS:
                location = target/subdir; fresh_path = location/filename
                require(not fresh_path.exists(),'Output appeared before its calculation')
                log = output/(Path(script).stem+'.log')
                with log.open('w',encoding='utf-8') as stream:
                    proc = subprocess.run([sys.executable,str(location/script)],cwd=location,env=env,
                        stdout=stream,stderr=subprocess.STDOUT,timeout=600,check=False)
                require(proc.returncode == 0 and fresh_path.is_file(),'Fresh calculation failed: '+str(log))
                fresh = read_json(fresh_path)
                details = VALIDATORS[subdir](fresh,location)
                compare_reports(saved[subdir],fresh)
                report['fresh_checks'].append({'subdir':subdir,'status':'PASSED',
                    'fresh_report':fresh_path.relative_to(ROOT).as_posix(),'fresh_report_sha256':digest(fresh_path),**details})
                print('PASSED',subdir+'/'+script,flush=True)
            for name,sha in inputs.items():
                require((target/name).is_file() and digest(target/name) == sha,'Copied input changed: '+name)
            actual = {p.relative_to(target).as_posix() for p in target.rglob('*')
                      if p.is_file() and '__pycache__' not in p.parts}
            require(actual == all_names,'Fresh programs created unexpected files')
            check_manifest()
            report.update(copied_inputs_unchanged=True,original_package_unchanged=True,
                          fresh_Arb_k0_routes_recomputed=True,status='PASSED')
    except Exception as error:
        report['status']='FAILED'; report['error']=str(error)
    report['finished_utc']=datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2),flush=True)
    return int(report['status']=='FAILED')


if __name__=='__main__':
    raise SystemExit(main())
