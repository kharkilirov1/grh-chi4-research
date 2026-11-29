#!/usr/bin/env python3
"""Verify arithmetic phase round 3 and optionally reproduce all three programs.

Source-only mode uses the standard library: complete manifest/provenance,
exact rational certificate checks, selected independent Decimal calculations
and exact log-vector identities. Full mode removes every copied output JSON
before fresh execution, including both large fixed-point phase certificates.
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
PACKAGE = 'continuation/2026-11-29_arithmetic_phase_round3_audit'
PROGRAMS = (
    ('groups', 'check_groups.py', 'groups_checks.json'),
    ('shifts', 'check_phase_shifts.py', 'phase_shift_checks.json'),
    ('projections', 'check_projections.py', 'projection_checks.json'),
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
    require(provenance.get('original_user_archive_verified') is False,
            'Original archive verification must not be claimed')
    for flag in ('infinite_bounded_subsequence_proved','infinite_bounded_subsequence_verified',
                 'all_D_analytical_theorems_machine_verified','new_lean_declarations',
                 'new_lean_theorems_verified'):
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
    if n > 1: result[n] = 1
    return result


def mu(n):
    fs = factors(n)
    return 0 if any(e > 1 for e in fs.values()) else (-1)**len(fs)


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def step(x):
    return int(math.floor(x) % 4 in (1, 2))


def wave(x):
    return 1-2*step(x)


def logvec(x):
    x = F(x)
    answer = {p:F(e) for p,e in factors(x.numerator).items()}
    for p,e in factors(x.denominator).items(): answer[p] = answer.get(p,F())-e
    return {p:c for p,c in answer.items() if c}


def lin(*terms):
    result = {}
    for scalar, vector in terms:
        for p, c in vector.items(): result[p] = result.get(p,F())+scalar*c
    return {p:c for p,c in result.items() if c}


def value(vector):
    return sum((dec(c)*Decimal(p).ln() for p,c in vector.items()),Decimal())


def Hvec(V,X):
    X = F(X)
    return lin(*[(F(mu(n),n),logvec(X/n)) for n in range(1,math.floor(X)+1)
                 if math.gcd(n,V)==1 and mu(n)])


def sq(q,y):
    return sum(chi(n) for n in range(1,math.floor(y)+1) if math.gcd(n,q)==1)


def frac_record(record):
    return F(int(record['numerator']),int(record['denominator']))


def check_G(certificate):
    require(certificate['status']=='EXACT_RATIONAL_CERTIFICATE_PASSED'
            and certificate['odd_prime_cutoff']==1000 and certificate['sqrt_scale']==10**6,
            'G certificate metadata changed')
    primes = [p for p in range(3,1001,2) if factors(p)=={p:1}]
    require(len(primes)==certificate['odd_prime_count']==167,'G prime inventory changed')
    roots = certificate['sqrt_lower_numerators']
    require([row[0] for row in roots]==primes,'Missing or duplicate G prime')
    product = F(1)
    for p,k in roots:
        require(k==math.isqrt(p*10**12) and k>10**6,'Invalid square-root enclosure')
        theta_upper = F(k*k,(k-10**6)**2)
        product *= 1+(theta_upper-1)/p
    exponent = F(8016,31031)
    require(31**2<1001 and 0<exponent<1,'G tail rational prerequisites failed')
    tail = 1/(1-exponent)
    upper = product*tail
    require(frac_record(certificate['finite_product_upper'])==product<7
            and certificate['finite_product_strictly_below_7'] is True,'G finite product failed')
    require(frac_record(certificate['tail_log_upper'])==exponent
            and frac_record(certificate['tail_product_upper'])==tail,'G tail formula changed')
    require(frac_record(certificate['G_upper'])==upper
            and upper<F(9365158,10**6)<10
            and frac_record(certificate['simple_decimal_outer_bound'])==F(9365158,10**6)
            and certificate['asserted_simplified_strict_upper']==10,'G strict rational bound failed')
    close(certificate['G_upper_decimal_diagnostic'],dec(upper),'G display','1e-35')
    return upper


def small_group_controls():
    jumps=points=0
    for D in (10,24):
        originals={n:lin((F(-2*mu(n)*chi(n),n),logvec(F(D,n))))
                   for n in range(1,D+1,2) if mu(n)}
        groups={q:lin((F(-2*mu(q)*chi(q),q),Hvec(2*q,F(D,q))))
                for q in originals}
        for q in range(1,D+1,2):
            for alpha in (1,3,5):
                if math.gcd(alpha,q)!=1: continue
                t=F(alpha,q)
                direct=lin(*[(chi((n*t).numerator),c) for n,c in originals.items()
                             if (n*t).denominator==1])
                grouped=lin((chi(alpha),groups.get(q,{})))
                require(direct==grouped,'Independent merged-jump identity failed')
                jumps+=1
        for t in (F(0),F(1,D),F(1,3),F(1),F(3,2),F(4)):
            direct=lin(*[(step(n*t),c) for n,c in originals.items()])
            grouped=lin(*[(sq(q,q*t),c) for q,c in groups.items()])
            require(direct==grouped,'Independent group assembly failed')
            points+=1
    return jumps,points


def small_group_energy(D):
    T=Decimal(D).ln(); delta=T.ln().sqrt()/T**2
    qs=[q for q in range(1,D+1,2) if mu(q)]
    cut={F(1,D)}
    for q in qs:
        for alpha in range(1,int(q*delta)+1,2):
            v=F(alpha,q)
            if math.gcd(alpha,q)==1 and v>F(1,D) and dec(v)<delta: cut.add(v)
    edges=[dec(x) for x in sorted(cut)]+[delta]
    gc={q:Decimal(-2*mu(q)*chi(q))*value(Hvec(2*q,F(D,q)))/(q*T) for q in qs}
    dc={q:Decimal(-2*mu(q)*chi(q))*value(logvec(F(D,q)))/(q*T) for q in qs}
    total=diagonal=Decimal(); cross={R:Decimal() for R in (1,2,3,5,10)}
    for left,right in zip(edges,edges[1:]):
        mid=(left+right)/2; weight=(1/left-1/right)/4
        vals={q:c*sq(q,q*mid) for q,c in gc.items()}
        original=sum((c*step(q*mid) for q,c in dc.items()),Decimal())
        require(abs(original-sum(vals.values(),Decimal()))<Decimal('1e-80'),'Group energy assembly failed')
        total+=original**2*weight
        diagonal+=sum((x*x for x in vals.values()),Decimal())*weight
        for i,q in enumerate(qs):
            for r in qs[i+1:]:
                h=r//math.gcd(q,r)
                for R in cross:
                    if h>R: cross[R]+=2*vals[q]*vals[r]*weight
    return total,diagonal,cross,len(edges)-1


def check_groups(report,location):
    require(report['status']=='PASSED_FINITE_CONTROLS' and report['precision_dps']==80
            and report['numeric_tolerance']=='1e-65','Group metadata changed')
    false_flags(report,('original_user_archive_verified','all_D_analytic_theorems_machine_verified',
                       'infinite_bounded_subsequence_proved','new_Lean_theorems',
                       'high_precision_integrals_are_interval_certificates'))
    require(report['G_constant_has_exact_rational_certificate'] is True,'Missing exact G certificate')
    source_hashes(report,location,'check_groups.py')
    upper=check_G(report['G_certificate'])
    exact=report['exact_group_controls']
    require((exact['jump_cases'],exact['point_cases'],exact['exact_zero_nonsquarefree_cases'])==(961,361,158),
            'Group exact coverage changed')
    selected_jumps,selected_points=small_group_controls()
    scalar=report['scalar_controls']
    require(scalar['exact_smooth_convolution_cases']==scalar['finite_scalar_bound_cases']==42
            and 0<=num(scalar['max_value_to_bound_ratio'])<1,'Scalar group bound failed')
    individuals=rows(report['individual_group_controls'],'q',(1,3,5,7,11,15,21,35,105),'individual groups')
    for (q,),row in individuals.items():
        require(row['D']==4*q+1 and 0<num(row['K'])<=num(row['K_majorant'])+Decimal('1e-40')
                and 0<=num(row['full_group_energy'])<num(row['full_group_majorant']), 'Individual group bound failed')
        T=Decimal(row['D']).ln(); H=value(Hvec(2*q,F(row['D'],q)))
        close(row['full_group_energy'],H*H*num(row['K'])/(q*T*T),'individual energy','1e-38')
    for (D,),row in rows(report['energy_controls'],'D',(10,24,64,100),'group energies').items():
        require(0<=num(row['assembly_residual'])<Decimal('1e-65')
                and num(row['I_direct'])>=0 and num(row['group_diagonal'])>=0,'Group residual failed')
        if D in (10,24):
            energy,diag,cross,pieces=small_group_energy(D)
            close(row['I_direct'],energy,'independent I','1e-38')
            close(row['group_diagonal'],diag,'independent group diagonal','1e-38')
            require(row['piece_intervals']==pieces,'Group step coverage changed')
        for (R,),cut in rows(row['height_cutoffs'],'R',(1,2,3,5,10),'height cutoffs').items():
            close(num(row['I_direct'])-num(cut['high_cross']),cut['diagonal_plus_low_cross'],
                  'signed energy reconstruction','1e-38')
            require(abs(num(cut['diagonal_plus_low_cross']))<=num(cut['safe_bound_using_certified_G_upper']),
                    'Height majorant failed')
            if D in (10,24): close(cut['high_cross'],cross[R],'independent high correlations','1e-38')
    combinatorial=report['combinatorial_controls']
    require(combinatorial['squarefree_pair_cases']==5460
            and combinatorial['rational_polynomial_endpoint']=={'left':676,'right':675,'strict':True},
            'Group combinatorial coverage changed')
    for (R,),row in rows(combinatorial['graph_degree_checks'],'R',range(1,11),'graph degrees').items():
        require(row['bound']==R*(R-1) and 0<=row['max_degree']<=row['bound'],'Graph degree failed')
    for (D,),row in rows(combinatorial['sign_removed_counterexample_controls'],'D',(22027,100000),'sign-free models').items():
        require(20*row['band_count']>D and num(row['common_interval_energy'])>=num(row['proven_lower_bound'])>0,
                'Sign-free finite model failed')
        close(row['common_interval_energy'],Decimal(D)*num(row['common_plateau_value'])**2/32,
              'sign-free plateau energy','1e-35')
    return {'exact_G_prime_count':167,'exact_G_upper_below_10':True,
            'recorded_merged_jumps':961,'recorded_group_points':361,
            'independent_selected_jumps':selected_jumps,'independent_selected_points':selected_points,
            'independent_group_energy_cutoffs':[10,24], 'recorded_energy_cutoffs':[10,24,64,100],
            'scope':'Exact rational G certificate and selected exact/Decimal controls; high-D sign-free models rerun only in full mode'}


@lru_cache(None)
def rational_log(n):
    """Independent rational series envelope; no imported numerical library."""
    def series(z):
        total=sum((2*z**(2*j+1)/F(2*j+1) for j in range(60)),F())
        tail=2*z**121/(121*(1-z*z)) if z else F()
        return total,total+tail
    k=n.bit_length()-1
    l2,u2=series(F(1,3))
    lo,hi=series(F(n-2**k,n+2**k))
    return k*l2+lo,k*u2+hi


def interval(record):
    require(record['denominator_power_of_two']==160,'Unexpected interval grid')
    lo,hi=F(int(record['lower_numerator']),2**160),F(int(record['upper_numerator']),2**160)
    require(lo<=hi,'Reversed interval')
    require(F(record['lower_decimal'])<=lo and F(record['upper_decimal'])>=hi,
            'Decimal display is not outward')
    return lo,hi


def zero_interval(record,label):
    lo,hi=interval(record)
    require(lo<=0<=hi and max(abs(lo),abs(hi))<F(1,10**27),'Failed interval residual: '+label)


def contained(outer,inner,label):
    require(outer[0]<=inner[0]<=inner[1]<=outer[1],'Interval formula enclosure failed: '+label)


def check_shifts(report,location):
    require(report['status']=='PASSED_FINITE_INTERVAL_CHECKS' and report['bits']==160
            and report['log_terms']==60 and report['residual_tolerance']=='1e-27','Shift metadata changed')
    false_flags(report,('uses_float_or_external_numerical_library','original_user_archive_verified',
                       'all_D_analytical_theorems_machine_verified','bounded_subsequence_at_phase_zero_proved',
                       'new_lean_theorems_verified'))
    source_hashes(report,location,'check_phase_shifts.py')
    ec=report['exact_controls']
    require(ec['log_remainder_below_unit'] is True and int(ec['log_remainder_numerator'])==9
            and int(ec['log_remainder_denominator'])==4*121*3**121
            and 9*2**160<4*121*3**121,'Log remainder certificate failed')
    constants={'exp5_taylor_lower':sum((F(5**k,math.factorial(k)) for k in range(7)),F()),
               'exp5_taylor7_lower':sum((F(5**k,math.factorial(k)) for k in range(8)),F()),
               'enlarged_window_energy_budget':F(121,120)*(F(1,50)+F(5,6)),
               'symmetric_mean_difference_energy_budget':F(3,800)+F(5,128)+F(1,256000)+F(3,65536),
               'additive_symmetric_mean_center_bound':F(14,1024)/(1-F(1,400**2)),
               'additive_symmetric_mean_lower_edge_bound':F(1,102400),
               'additive_symmetric_mean_upper_edge_bound':F(14400,249001)}
    constants['additive_symmetric_mean_total_bound']=sum((constants[k] for k in (
        'additive_symmetric_mean_center_bound','additive_symmetric_mean_lower_edge_bound',
        'additive_symmetric_mean_upper_edge_bound')),F())
    for key,v in constants.items(): require(F(ec[key])==v,'Shift rational constant changed: '+key)
    require(constants['exp5_taylor_lower']>100 and constants['exp5_taylor7_lower']>125
            and constants['enlarged_window_energy_budget']<1
            and constants['symmetric_mean_difference_energy_budget']<F(1,16)
            and constants['additive_symmetric_mean_total_bound']<F(1,8),'Shift strict constants failed')
    for key in ('exp5_above_100','exp5_above_125','symmetric_mean_difference_energy_below_1_over_16',
                'additive_symmetric_mean_below_1_over_8'): require(ec[key] is True,'Missing exact flag')
    weighted_cases=0
    for D in (2,3,10,30):
        a=F(1,D)
        for h in (a/2,a/8,a/100):
            for v in (a,a+h/3,a+h,a+2*h,a+5*h):
                left=max(a,v-h); integral=F() if left>=v else 1/left-1/v
                require(integral<=h*(1+D*h)/(v*v),'Transferred weighted length failed')
                weighted_cases+=1
    require(ec['weighted_jump_length_cases']==weighted_cases==60,'Weighted shift coverage changed')
    phase_points=0
    for (D,),row in rows(report['phase_certificates'],'D',(22027,100000),'phase certificates').items():
        hlo,hhi=interval(row['H2']); elo,ehi=interval(row['band_energy'])
        require(F(row['quoted_H2_interval'][0])<hlo<=hhi<F(row['quoted_H2_interval'][1])
                and F(row['quoted_energy_interval'][0])<elo<=ehi<F(row['quoted_energy_interval'][1]),
                'Quoted phase interval failed')
        tl,tu=rational_log(D)
        contained((elo,ehi),(D*hlo*hlo/(3*tu*tu),D*hhi*hhi/(3*tl*tl)),'phase band energy')
        phases=[F(4*D-1,4*D)+v for v in (F(),F(1,D),F(5,4*D),F(3,2*D))]
        for (p,),test in rows(row['direct_plateau_checks'],'phase',[str(v) for v in phases],'phase plateau grid').items():
            sign=1 if F(p)==phases[0] else -1
            require(test['expected_sign']==sign,'Phase sign changed')
            actual=interval(test['direct_A']); predicted=(hlo/tu,hhi/tl)
            if sign<0: predicted=(-predicted[1],-predicted[0])
            require(max(actual[0],predicted[0])<=min(actual[1],predicted[1]),'Phase plateau intervals disjoint')
            zero_interval(test['residual'],'phase plateau');phase_points+=1
    jump_grid=((30,1,1),(30,1,3),(30,5,3),(30,1,5),(30,3,5),(30,1,7),(30,1,9),
               (100,1,11),(100,3,11),(100,5,21),(100,1,15),(100,7,15),(100,9,35))
    for (D,alpha,q),row in rows(report['rational_jump_certificates'],('D','alpha','q'),jump_grid,'rational jumps').items():
        direct,grouped=interval(row['direct']),interval(row['grouped'])
        residual=interval(row['residual']);zero_interval(row['residual'],'merged jump')
        require(residual==(direct[0]-grouped[1],direct[1]-grouped[0]),'Jump interval subtraction mismatch')
        require(row['exact_zero']==(direct==grouped==(F(),F())),'Exact zero flag changed')
        if q==9: require(row['exact_zero'] is True,'Nonsquarefree jump failed')
    shift_grid=[(D,str(h)) for D in (10,30,100) for h in
                (F(1,4*D),F(1,8*D),F(1,10*D*D),-F(1,4*D),-F(1,8*D),-F(1,10*D*D))]
    for (D,hs),row in rows(report['finite_shift_energy_checks'],('D','h'),shift_grid,'finite shifts').items():
        h=F(hs);en=interval(row['energy']);bound=interval(row['new_bound']);tl,tu=rational_log(D)
        rational=240*D*abs(h)*(1+abs(h)*D*D/2)*(1+D*h if h>0 else 1)
        contained(bound,(rational/(tu*tu),rational/(tl*tl)),'signed shift bound')
        require(row['integration_upper']=='1/2' and row['intervals']>0
                and row['upper_below_bound_lower'] is True and 0<=en[0]<=en[1]<=bound[0],
                'Finite shift energy estimate failed')
    return {'phase_cutoffs':[22027,100000],'recorded_phase_plateau_points':phase_points,
            'rational_jump_certificates':13,'signed_shift_energy_cases':18,
            'exact_weighted_length_cases':60,'integer_interval_bits':160,
            'scope':'Exact validation of recorded outward envelopes and rational constants; high-D sums rerun only in full mode'}


def selected_projection_controls():
    points=bridge=reconstruction=0
    for D in (5,30):
        for p,q in ((3,5),(5,7)):
            M=p*q
            for t in (F(),F(1,D),F(1,3),F(1)):
                direct=lin(*[(F(mu(n)*chi(n)*wave(n*(t+F(4*j,M))),M*n),logvec(F(D,n)))
                             for j in range(M) for n in range(1,D+1,2) if mu(n)])
                projected=lin(*[(F(chi(M)*mu(g)*mu(n)*chi(n)*wave(M*n*t),M*n),logvec(F(D,g*n)))
                                for g in (1,p,q,M) for n in range(1,D//g+1)
                                if mu(n)*chi(n) and math.gcd(n,M)==1])
                require(direct==projected,'Independent exact projection identity failed');points+=1
        for q in (1,3,5):
            H=Hvec(2*q,F(D,q));ds=[d for d in range(1,q+1) if q%d==0]
            for t in (F(),F(1,D),F(1,q),F(3,q)):
                lhs=lin((F(-2*mu(q)*chi(q)*sq(q,q*t),q),H))
                multiplier=sum(mu(d)*chi(d)*(wave(d*t)-1) for d in ds)
                require(lhs==lin((F(multiplier,q),H)),'Independent group filter identity failed');bridge+=1
        for k in (1,3,9,35):
            terms=[]
            for q in range(1,D+1,2):
                if not mu(q):continue
                multiplier=math.prod(1-p for p in factors(math.gcd(k,q)))
                terms.append((F(multiplier,q),Hvec(2*q,F(D,q))))
            rhs=lin(*[(mu(n),logvec(F(D,n))) for n in range(1,min(D,k)+1) if k%n==0])
            require(lin(*terms)==rhs,'Independent group frequency reconstruction failed');reconstruction+=1
    return points,bridge,reconstruction


def check_projections(report,location):
    require(report['status']=='PASSED_FINITE_CONTROLS' and report['identity_tolerance']=='1e-65',
            'Projection metadata changed')
    false_flags(report,('energy_diagnostics_are_interval_certificates','all_D_analytical_theorems_machine_verified',
                       'infinite_bounded_subsequence_verified','new_lean_theorems_verified','original_user_archive_verified'))
    source_hashes(report,location,'check_projections.py')
    require((report['exact_projection_points'],report['exact_group_projection_bridge_points'],
             report['exact_fourier_multiplier_cases'],report['exact_product_projection_frequency_cases'],
             report['exact_group_frequency_reconstruction_cases'])==(112,126,11044,1300,36),
            'Projection coverage changed')
    for _,row in rows(report['projection_cases'],('D','M'),
                     [(D,M) for D in (5,10,30,100) for M in (15,21,35,77)],'projection inventory').items():
        require(row['points']==7,'Projection point count changed')
    constants={'rough_energy_coefficient':F(3169,2048),'rough_energy_ceiling':F(25,16),
               'cross_coefficient':F(7,8),'projection_square_coefficient':F(49,400),
               'M_ge_D_return_ceiling':F(7,8)+F(49,80000),'endpoint_exp10_lower':F(65,24)**10,
               'exp12over5_lower':sum((F(12,5)**j/math.factorial(j) for j in range(9)),F())}
    require(set(report['rational_constant_checks'])==set(constants),'Projection constants inventory changed')
    for key,v in constants.items(): require(F(report['rational_constant_checks'][key])==v,'Projection constant mismatch')
    require(F(3169,2048)<F(25,16) and 2*F(5,4)*F(7,20)==F(7,8)
            and F(7,8)+F(49,80000)<F(9,10) and F(65,24)**10>20000
            and constants['exp12over5_lower']>10 and F(3,12500)<F(1,4096),'Projection strict constants failed')
    selected=selected_projection_controls()
    for (D,p,q),row in rows(report['energy_diagnostics'],('D','p','q'),
                           ((96,3,5),(100,7,11),(160,11,13),(200,13,17)),'projection energies').items():
        require(row['right_endpoint']=='1/64' and row['step_intervals']>0,'Auxiliary interval changed')
        I,Q,C,E=(num(row[k]) for k in ('I','Q_energy','cross','complement_energy'))
        require(I>=0 and Q>=0 and E>=0 and num(row['quadratic_identity_residual'])<Decimal('1e-65'),
                'Projection positivity/residual failed')
        close(I-E,2*C-Q,'projection mixed square','1e-65')
        T=Decimal(D).ln();M=p*q;b=dec(F(3169,2048))
        ib=b*D/T**2; qb=Decimal(D)/M**2*(1+T/4)**2
        rb=2*b.sqrt()*D/(M*T)*(1+T/4)+qb
        for key,expected in (('general_I_bound',ib),('general_Q_bound',qb),('general_return_bound',rb)):
            close(row[key],expected,key,'1e-60')
        require(I<=ib and Q<=qb and abs(I-E)<=rb,'Projection general bound failed')
    return {'recorded_exact_projection_points':112,'recorded_group_filter_points':126,
            'recorded_fourier_multiplier_cases':11044,'recorded_product_filter_frequencies':1300,
            'recorded_reconstruction_cases':36,'independent_projection_points':selected[0],
            'independent_group_filter_points':selected[1],'independent_reconstruction_cases':selected[2],
            'rational_constants':7,'auxiliary_energy_cases':4,
            'scope':'Exact selected projection/filter identities and stored Decimal energies; no all-D or phase-zero subsequence certification'}


VALIDATORS={'groups':check_groups,'shifts':check_shifts,'projections':check_projections}


def compare_reports(a,b,path):
    if a==b:return
    require(type(a) is type(b),'JSON type changed: '+path)
    if isinstance(a,dict):
        require(a.keys()==b.keys(),'JSON keys changed: '+path)
        for key in a:compare_reports(a[key],b[key],path+'/'+key)
    elif isinstance(a,list):
        require(len(a)==len(b),'JSON list length changed: '+path)
        for i,(x,y) in enumerate(zip(a,b)):compare_reports(x,y,path+'/'+str(i))
    elif isinstance(a,str) and not path.startswith('shifts/') and '/G_certificate/' not in path:
        try:x,y=Decimal(a),Decimal(b)
        except Exception:require(a==b,'Exact text changed: '+path)
        else:
            tol=Decimal('1e-30') if path.startswith('groups/') else Decimal('1e-60')
            require(abs(x-y)<=tol*(1+abs(y)),'Fresh numerical mismatch: '+path)
    else:require(a==b,'Exact output changed: '+path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--output',default='verification/latest_arithmetic_phase_round3')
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
                compare_reports(saved[subdir],fresh,subdir)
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
                          fresh_large_fixed_point_phase_certificates_recomputed=True,
                          exact_G_certificate_recomputed=True,status='PASSED')
    except Exception as error:
        report['status']='FAILED'; report['error']=str(error)
    report['finished_utc']=datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2),flush=True)
    return int(report['status']=='FAILED')


if __name__=='__main__':
    raise SystemExit(main())
