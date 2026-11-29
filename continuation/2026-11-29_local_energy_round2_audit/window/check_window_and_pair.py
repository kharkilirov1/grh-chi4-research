#!/usr/bin/env python3
"""Independent finite controls for the endpoint, local diagonal and two-prime layer.

Requirements: numpy, mpmath, python-flint. No user archive is consumed.
Analytic all-D results are paper arguments; this is not a Lean formalization.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import arb, ctx

mp.mp.dps = 80
ctx.prec = 192


def chi(n: int) -> int:
    return (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)


def S(n: int) -> int:
    return int(n % 4 in (1, 2))


def sieve(limit: int):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    mu = np.ones(limit + 1, dtype=np.int8)
    mu[0] = 0
    for p in range(2, limit + 1):
        if prime[p]:
            mu[p::p] *= -1
            if p * p <= limit:
                prime[p*p::p] = False
                mu[p*p::p*p] = 0
    return mu, [int(p) for p in np.flatnonzero(prime)]


def rational_certificates():
    def exp_lower(x, terms):
        return sum((x**k / math.factorial(k) for k in range(terms + 1)), Fraction(0))
    entries = [
        ('exp10_lower', exp_lower(Fraction(10), 20), Fraction(20000), '>'),
        ('endpoint_ratio', Fraction(100, 20000), Fraction(7,20)**5, '<'),
        ('endpoint_energy', Fraction(101,100)**5 / (80*Fraction(13,20)**4), Fraction(3,40), '<'),
        ('exp12over5_lower', exp_lower(Fraction(12,5), 8), Fraction(10), '>'),
        ('X_at_10', Fraction(12,5), Fraction(25,16)**2, '<'),
        ('diagonal_error', Fraction(64,63)+Fraction(51,80), Fraction(2), '<'),
        ('phase_strip_constant', Fraction(1552,65), Fraction(24), '<'),
        ('two_prime_divisor_bound', Fraction(259,216)+Fraction(9,256), Fraction(2), '<'),
        ('C2_sign_rational', Fraction(1,8)*(Fraction(2,323)+Fraction(4,45)), Fraction(691,58140), '='),
    ]
    result = []
    for name, left, right, relation in entries:
        ok = left > right if relation == '>' else left < right if relation == '<' else left == right
        assert ok, (name, left, right)
        result.append(dict(name=name, left=str(left), relation=relation, right=str(right), passed=ok))
    count = 0
    for j in range(1401):
        h = Fraction(j, 7)
        for parity in (0,1):
            total = sum(k for k in range(202) if k < h and k % 2 == parity)
            assert total <= (h+1)**2/4
            count += 1
    return result, count


@lru_cache(None)
def periodic_runs(m, n):
    L = 4 * math.lcm(m, n)
    runs = []
    start = None
    for k in range(L + 1):
        active = k < L and S(k//m)*S(k//n)
        if active and start is None:
            start = k
        if not active and start is not None:
            assert start > 0
            runs.append((start,k))
            start = None
    return L, tuple(runs)


@lru_cache(None)
def gamma_mp(m, n):
    L, runs = periodic_runs(m,n)
    return mp.fsum(mp.digamma(mp.mpf(b)/L)-mp.digamma(mp.mpf(a)/L) for a,b in runs)/L


@lru_cache(None)
def gamma_mp_cot(m,n):
    L, _ = periodic_runs(m,n)
    return mp.pi/L * mp.fsum((S(k//m)*S(k//n)-S((k-1)//m)*S((k-1)//n))*mp.cot(mp.pi*k/L)
                              for k in range(1,L//2))


@lru_cache(None)
def gamma_arb(m,n):
    L, runs = periodic_runs(m,n)
    return sum(((arb(b)/L).digamma()-(arb(a)/L).digamma() for a,b in runs),arb(0))/L


@lru_cache(None)
def gamma_arb_cot(m,n):
    L, _ = periodic_runs(m,n)
    total = arb(0)
    for k in range(1,L//2):
        jump = S(k//m)*S(k//n)-S((k-1)//m)*S((k-1)//n)
        if jump:
            total += jump*(arb.pi()*k/L).cot()
    return arb.pi()*total/L


def finite_two_prime(primes):
    records=[]
    for P in (5,7,11,17):
        ps=[p for p in primes if 2<p<=P]
        kap={p:mp.mpf(p)/(p+1) for p in ps}
        rho0=4/mp.pi**2
        cdiv=mp.fsum(rho0/2*chi(p)*chi(q)*kap[p]*kap[q]*gamma_mp(1,p*q)
                     for i,p in enumerate(ps) for q in ps[i+1:])
        direct=mp.fsum(rho0/2*chi(p)*chi(q)*kap[p]*kap[q]*(gamma_mp(1,p*q)+gamma_mp(p,q))
                       for i,p in enumerate(ps) for q in ps[i+1:])
        norm=mp.fsum(chi(p)*chi(q)*kap[p]*kap[q]*gamma_mp(p,q) for p in ps for q in ps)
        via_norm=norm/mp.pi**2-mp.fsum(mp.mpf(p)/(p+1)**2 for p in ps)/(4*mp.pi)+cdiv
        pair_error=max(abs(gamma_mp(m,n)-gamma_mp_cot(m,n))
                       for m,n in [(1,p*q) for i,p in enumerate(ps) for q in ps[i+1:]]+
                                  [(p,q) for p in ps for q in ps])
        assert abs(direct-via_norm)<mp.mpf('1e-60')
        assert pair_error<mp.mpf('1e-60') and abs(cdiv)<2
        record={'P':P,'odd_primes':ps,'direct':mp.nstr(direct,75),'via_norm':mp.nstr(via_norm,75),
                'identity_residual':mp.nstr(abs(direct-via_norm),10),
                'kernel_route_max_residual':mp.nstr(pair_error,10),
                'H_norm_squared':mp.nstr(norm,75),'C_div':mp.nstr(cdiv,75)}
        records.append(record)
    coeff=-arb(5)/(4*arb.pi()**2)
    first=coeff*(gamma_arb(1,15)+gamma_arb(3,5))
    second=coeff*(gamma_arb_cot(1,15)+gamma_arb_cot(3,5))
    threshold=-arb(691)/58140
    assert first<threshold and second<threshold and first.overlaps(second)
    assert abs(mp.mpf(records[0]['direct'])-mp.mpf('-0.01575524602624465926'))<mp.mpf('1e-20')
    cert={'bits':ctx.prec,'digamma_route':first.str(70),'cot_route':second.str(70),
          'threshold':'-691/58140','digamma_below_threshold':bool(first<threshold),
          'cot_below_threshold':bool(second<threshold),'overlap':bool(first.overlaps(second)),
          'scope':'Interval certificate for finite pair {3,5} only'}
    return records,cert


def arithmetic_controls(mu):
    nmax=5000
    convolution=np.zeros(nmax+1,dtype=np.int32)
    for n in range(1,nmax+1):
        convolution[n::n]+=int(mu[n])
    assert convolution[1]==1 and np.all(convolution[2:]==0)
    count=0
    smallest_margin=mp.inf
    largest_normalized_error=mp.mpf(0)
    for n in range(1,nmax+1):
        count+=int(n%2 and mu[n]!=0)
        error=abs(count-4*n/mp.pi**2)
        margin=mp.mpf('1.5')*mp.sqrt(n)-error
        assert margin>0
        smallest_margin=min(smallest_margin,margin)
        largest_normalized_error=max(largest_normalized_error,error/mp.sqrt(n))
    return {'exact_mobius_convolution_cases':nmax,'odd_squarefree_cases':nmax,
            'minimum_margin_diagnostic':mp.nstr(smallest_margin,40),
            'max_error_over_sqrtx_diagnostic':mp.nstr(largest_normalized_error,40)}


def numerical_windows(mu):
    records=[]
    for D in (22027,100000,1000000):
        n=np.arange(1,D+1,dtype=np.int64)
        nf=n.astype(np.float64)
        ch=(n%4==1).astype(np.int8)-(n%4==3).astype(np.int8)
        T=math.log(D); X=T*T/math.sqrt(math.log(T)); H=(D**4*T*T)**0.2
        left=D-H; first=math.floor(left)
        b=np.zeros(D+1)
        b[1:]=mu[1:D+1]*ch*np.log(D/nf)/nf
        tail=np.cumsum(b[::-1])[::-1]
        integral=((first+1-left)*tail[first+1]**2+float(np.dot(tail[first+2:],tail[first+2:])))/T**2
        majorant=((H+1)**5-1)/(80*T*T*(D-H)**4)
        assert 0<=integral<majorant<3/40
        z=nf/X
        maxk=math.floor(D/X)+1
        k=np.arange(1,maxk+1,dtype=np.int64)
        sv=((k%4==1)|(k%4==2)).astype(float)
        accum=np.concatenate(([0.],np.cumsum(sv/(k*(k+1)))))
        active=nf>X
        za=z[active];ka=np.floor(za).astype(np.int64)
        Fa=accum[ka-1]+(((ka%4==1)|(ka%4==2)).astype(float))*(1/ka-1/za)
        coeff=(mu[1:D+1][active].astype(np.int64)**2)*(ch[active].astype(np.int64)**2)
        diagonal=float(np.sum(coeff*np.log(D/nf[active])**2/nf[active]*Fa))/T**2
        leading=(T-math.log(X))**3/(3*math.pi*T*T)
        rigorous_budget=X/(X-1)+(math.pi/4)*(4.5+6/T)/math.sqrt(X)
        assert abs(diagonal-leading)<rigorous_budget<2
        strip_bound=H/(2*D*(D-H))+3*H/(2*T*(D-H))+16*H/(D*T)+48*H/(D*T*T)
        assert 0<strip_bound<24*(H/D)/T
        records.append({'D':D,'T':T,'X':X,'H':H,'H_over_D':H/D,
                        'terminal_energy_float64':integral,'terminal_analytic_majorant_float64':majorant,
                        'local_diagonal_float64':diagonal,'local_diagonal_leading_float64':leading,
                        'local_diagonal_residual_float64':diagonal-leading,
                        'local_diagonal_analytic_budget_float64':rigorous_budget,
                        'phase_strip_analytic_budget_float64':strip_bound,
                        'phase_strip_coarse_budget_float64':24*(H/D)/T})
    return records


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=Path(__file__).with_name('window_pair_checks.json'))
    args=parser.parse_args()
    constants,parity_count=rational_certificates()
    mu,primes=sieve(1000000)
    finite_pairs,interval=finite_two_prime(primes)
    report={'status':'PASSED','paper_all_D_bounds_formalized':False,'full_target_proved':False,
            'original_user_archive_verified':False,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'expectations_sha256':hashlib.sha256(Path(__file__).with_name('EXPECTATIONS.md').read_bytes()).hexdigest(),
            'rational_certificates':constants,'exact_parity_cases':parity_count,
            'arithmetic_controls':arithmetic_controls(mu),'two_prime_checks':finite_pairs,
            'C2_5_arb_certificate':interval,'window_diagonal_diagnostics':numerical_windows(mu),
            'numeric_precision':'mpmath 80 decimal digits; Arb 192 bits; large windows binary64',
            'scope':'Exact finite identities, one finite interval certificate, and numerical diagnostic budgets; no infinite target proof'}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({'status':report['status'],'rational_certificates':len(constants),'exact_parity_cases':parity_count,
                      'two_prime_P':[r['P'] for r in finite_pairs],
                      'terminal_D':[r['D'] for r in report['window_diagonal_diagnostics']],
                      'C2_interval_certificate':True,'full_target_proved':False,'output':str(args.output)},ensure_ascii=False))


if __name__=='__main__':
    main()
