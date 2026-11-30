#!/usr/bin/env python3
"""Rigorous finite sign certificate for the actual D=22027 family.

Requires numpy and python-flint. All arithmetic entering the certificate after
the Arb-to-dyadic conversion is integer interval arithmetic. A float sort is
only a proposal: its complete rational ordering is checked exactly.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from flint import arb, ctx

BITS = 128
SCALE = 1 << BITS
ENERGY_SCALE = SCALE * SCALE


def enclose(x):
    z = x * SCALE
    return (int(z.lower().floor().unique_fmpz()),
            int(z.upper().ceil().unique_fmpz()))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def neg(x):
    return -x[1], -x[0]


def square(x):
    a, b = x
    return (0 if a <= 0 <= b else min(a*a, b*b), max(a*a, b*b))


def product(x, y):
    a, b = x
    c, d = y
    z = (a*c, a*d, b*c, b*d)
    return min(z), max(z)


def ratmul(x, p, q):
    assert q > 0 and p >= 0
    return x[0]*p//q, -((-x[1]*p)//q)


def integrate_value(x, a, b):
    # A and B are exact positive rationals (numerator, denominator).
    # Integral (1/4) int_a^b x(t)/t^2 dt for a constant interval x.
    p = a[1]*b[0] - b[1]*a[0]
    q = 4*a[0]*b[0]
    assert p >= 0
    return ratmul(x, p, q)


def rational_compare(a, b):
    d = a[0]*b[1] - b[0]*a[1]
    return (d > 0) - (d < 0)


def display(x, scale=ENERGY_SCALE):
    # Decimal strings below are outward-rounded rational endpoints.
    power = 10**24
    lo = x[0]*power//scale
    hi = -((-x[1]*power)//scale)
    def f(z):
        sg = '-' if z < 0 else ''
        z = abs(z)
        return sg + str(z//power) + '.' + str(z%power).zfill(24)
    return {'lower': f(lo), 'upper': f(hi),
            'lower_numerator': str(x[0]), 'upper_numerator': str(x[1]),
            'denominator': str(scale)}


def mobius(n):
    mu = np.ones(n+1, dtype=np.int8)
    prime = np.ones(n+1, dtype=np.bool_)
    prime[:2] = False
    for p in range(2, n+1):
        if prime[p]:
            mu[p::p] *= -1
            prime[2*p::p] = False
            if p*p <= n:
                mu[p*p::p*p] = 0
    mu[0] = 0
    return mu


def run(D):
    ctx.prec = 224
    E = 2*D
    T, L = arb(D).log(), arb(E).log()
    assert T >= 10
    bD = enclose(T.log().sqrt() / (T*T))
    bE = enclose(L.log().sqrt() / (L*L))
    assert bD[1]-bD[0] == 1 and bE[1]-bE[0] == 1
    lo, mid = (1,E), (1,D)
    cuts = [mid, (bE[0],SCALE), (bD[0],SCALE)]
    assert all(rational_compare(a,b)<0 for a,b in zip([lo]+cuts,cuts))
    mu = mobius(E)
    wu, wv, tail = [(0,0)]*(E+1), [(0,0)]*(E+1), [(0,0)]*(E+1)
    ks, ns = [], []
    for n in range(1,E+1,2):
        if not mu[n]:
            continue
        a = int(mu[n])*(1 if n%4 == 1 else -1)
        ln = arb(n).log()
        if n <= D:
            wu[n] = enclose(-2*a*(T-ln)/n)
        wv[n] = enclose(-2*a*(L-ln)/n)
        tail[n] = enclose(a*(L-ln)/n)
        maxk = bD[1]*n//SCALE
        if maxk:
            k = np.arange(1,maxk+1,2,dtype=np.int64)
            ks.append(k)
            ns.append(np.full(len(k),n,dtype=np.int64))
    k = np.concatenate(ks)
    n = np.concatenate(ns)
    raw_events = len(k)
    order = np.argsort(k.astype(np.float64)/n, kind='stable')
    k, n = k[order], n[order]
    del order, ks, ns
    # These products fit int64 for all allowed input parameters in this check.
    assert E*int(k.max()) < 2**62
    dif = k[1:]*n[:-1]-k[:-1]*n[1:]
    assert np.all(dif >= 0), 'The proposed float sorting was not rationally ordered'
    starts = np.r_[0, np.flatnonzero(dif != 0)+1]
    ends = np.r_[starts[1:], raw_events]
    del dif
    # There must be no event in either uncertain endpoint interval. This also
    # establishes that the coefficient is constant across its whole enclosure.
    for b in [bD,bE]:
        left,right = 0,raw_events
        # Exact lower_bound for the first event >= the lower endpoint.
        # No float search or heuristic neighborhood enters this certificate.
        while left < right:
            middle = (left+right)//2
            if int(k[middle])*SCALE < b[0]*int(n[middle]):
                left = middle+1
            else:
                right = middle
        if left < raw_events:
            assert int(k[left])*SCALE > b[1]*int(n[left])
    totals = {'old':(0,0), 'new':(0,0), 'cross':(0,0), 'new_band':(0,0)}
    u = (0,0)
    v = (0,0)
    prev = lo
    region = 0
    values_at_end = {}

    def add_segment(a, b, reg):
        if rational_compare(a,b) == 0:
            return
        if reg < 2:
            z = integrate_value(square(v),a,b)
            totals['new'] = add(totals['new'],z)
            if reg == 0:
                totals['new_band'] = add(totals['new_band'],z)
        if reg >= 1:
            totals['old'] = add(totals['old'],integrate_value(square(u),a,b))
        if reg == 1:
            z = integrate_value(product(u,sub(v,u)),a,b)
            totals['cross'] = add(totals['cross'],(2*z[0],2*z[1]))

    for start,end in zip(starts,ends):
        start,end = int(start),int(end)
        point = (int(k[start]),int(n[start]))
        if rational_compare(point,cuts[-1])>0:
            break
        while region < 3 and rational_compare(cuts[region],point) <= 0:
            add_segment(prev,cuts[region],region)
            prev = cuts[region]
            if region in (1,2):
                values_at_end[region]=(u,v)
            region += 1
        if region < 3:
            add_segment(prev,point,region)
        prev = point
        for j in range(start,end):
            nn = int(n[j])
            sign = 1 if int(k[j])%4 == 1 else -1
            u = add(u,wu[nn] if sign==1 else neg(wu[nn]))
            v = add(v,wv[nn] if sign==1 else neg(wv[nn]))
    while region < 3:
        add_segment(prev,cuts[region],region)
        prev = cuts[region]
        if region in (1,2):
            values_at_end[region]=(u,v)
        region += 1

    # Add rigorously bounded short slivers from b_lo to the actual delta.
    # For a signed constant, integration over a subinterval of the full sliver
    # lies between min(0,full_lower) and max(0,full_upper).
    def sliver(z,b):
        z = integrate_value(z,(b[0],SCALE),(b[1],SCALE))
        return min(0,z[0]),max(0,z[1])
    uE,vE = values_at_end[1]
    uD,_ = values_at_end[2]
    totals['new']=add(totals['new'],sliver(square(vE),bE))
    totals['old']=add(totals['old'],sliver(square(uD),bD))
    z=sliver(product(uE,sub(vE,uE)),bE)
    totals['cross']=add(totals['cross'],(2*z[0],2*z[1]))

    W=(0,0)
    independently_N=(0,0)
    for j in range(E,D,-1):
        W=add(W,tail[j])
        independently_N=add(independently_N,square(W))
    assert max(independently_N[0],totals['new_band'][0]) <= min(independently_N[1],totals['new_band'][1])
    excess=sub(sub(totals['new'],totals['old']),totals['new_band'])
    cross=totals['cross']
    assert cross[0]*50 > 3*ENERGY_SCALE
    assert excess[0]*100 > 9*ENERGY_SCALE
    # Normalized old/new energies, with Arb interval representation retained.
    def toarb(z):
        return arb(z[0]+z[1],z[1]-z[0])/(2*ENERGY_SCALE)
    # display() accepts integer enclosures at SCALE, if requested.
    ID=enclose(toarb(totals['old'])/(T*T))
    IE=enclose(toarb(totals['new'])/(L*L))
    predicted = {
        'I_D':('0.00661601919','0.00661601922',ID,SCALE),
        'cross':('0.06415217914','0.06415217917',cross,ENERGY_SCALE),
        'M_minus_O':('0.09007937151','0.09007937155',excess,ENERGY_SCALE)}
    for name,(aa,bb,z,ss) in predicted.items():
        zball=arb(z[0]+z[1],z[1]-z[0])/(2*ss)
        assert zball>arb(aa) and zball<arb(bb),(name,str(zball))
    result={
        'status':'PASSED','D':D,'coefficient_bits':BITS,'arb_bits':ctx.prec,
        'raw_events':raw_events,'distinct_event_locations':len(starts),
        'rational_event_order_verified':True,'no_jumps_in_endpoint_enclosures':True,
        'independent_arithmetic_tail_check':True,
        'I_D':display(ID,SCALE),'I_2D':display(IE,SCALE),
        'cross':display(cross),'M_minus_O':display(excess),
        'N_event':display(totals['new_band']),
        'N_arithmetic_tail':display(independently_N),
        'proved_finite_statements':['X(22027)>3/50','M(22027)-O(22027)>9/100'],
        'target_proved':False,'all_scale_machine_proof':False,
        'new_lean_declarations':False,
        'original_coefficients':True,
        'scope':'finite interval certificate, with exact rational integration'}
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='sign_certificate.json')
    args=parser.parse_args()
    started=time.monotonic()
    result=run(22027)
    result['runtime_seconds']=round(time.monotonic()-started,3)
    result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(args.output).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({key:result[key] for key in ['status','D','raw_events','distinct_event_locations','I_D','cross','M_minus_O','runtime_seconds']},ensure_ascii=False))
