#!/usr/bin/env python3
"""Independent interval-integral checks for complete Gram entries."""
from fractions import Fraction as F
from pathlib import Path
import json
import mpmath as mp
import full_gram_gains as core

mp.mp.dps=80

def qmp(q):
    return mp.mpf(q.numerator)/q.denominator

def interval_weight(a,b,T):
    return (mp.digamma(qmp(b)/T)-mp.digamma(qmp(a)/T))/T

def s4(t):
    return mp.mpf(core.twice_s4(t.numerator,t.denominator))/2

def s12(t):
    return mp.mpf(core.twice_s12(t.numerator,t.denominator))/2

def period_integral(n,i,j=None):
    T=4*n
    edges={F(1),F(T+1)}
    if j is None:
        edges.update(F(a) for a in range(1,T+2))
    for k in ((i,) if j is None else (i,j)):
        for m in range(1,4*k+3,2):
            r=F(n*m,k)
            if 1<r<T+1:
                edges.add(r)
    edges=sorted(edges)
    total=mp.mpf(0)
    for a,b in zip(edges,edges[1:]):
        u=(a+b)/2
        product=s4(F(i,n)*u)*(s12(u) if j is None else s4(F(j,n)*u))
        if product:
            total += product*interval_weight(a,b,T)
    return total

def cot_entry(n,i,j):
    def half(i,j):
        return mp.fsum(core.chi4(m)*mp.cot(mp.pi*m/(4*j))*s4(F(m*i,j)) for m in range(1,2*j,2))
    return mp.pi*(half(i,j)+half(j,i))/(4*n)

def jump_entry(n,k):
    T=4*n
    a=mp.fsum(core.chi4(m)*core.twice_s12(n*m,k)*mp.digamma(mp.mpf(m)/(4*k)) for m in range(1,4*k,2))
    b=mp.fsum(core.chi12(j)*core.twice_s4(k*j,n)*mp.digamma(mp.mpf(j)/T) for j in range(1,T) if core.chi12(j))
    return -(a+b)/(2*T)

entries=[]
for n,i,j in ((3,1,3),(6,2,5),(12,7,11),(48,17,44),(384,113,384),(1536,769,1535)):
    interval=period_integral(n,i,j)
    cot=cot_entry(n,i,j)
    error=abs(interval-cot)
    assert error<mp.mpf('1e-70')
    entries.append(dict(kind='G-G',N=n,i=i,j=j,value=mp.nstr(cot,60),absolute_difference=mp.nstr(error,12)))
for n,k in ((3,1),(6,5),(12,11),(48,37),(384,271),(1536,1009)):
    interval=period_integral(n,k)
    jump=jump_entry(n,k)
    error=abs(interval-jump)
    assert error<mp.mpf('1e-70')
    entries.append(dict(kind='G-H12',N=n,k=k,value=mp.nstr(jump,60),absolute_difference=mp.nstr(error,12)))

mean=mp.fsum(core.S12[j%12]*interval_weight(F(j),F(j+1),12) for j in range(1,13))
norm=mp.fsum(core.S12[j%12]**2*interval_weight(F(j),F(j+1),12) for j in range(1,13))
errors={'mean':mp.nstr(abs(mean-mp.log(2+mp.sqrt(3))/mp.sqrt(3)),12),
        'norm2':mp.nstr(abs(norm-mp.pi/(2*mp.sqrt(3))),12)}
assert abs(mean-mp.log(2+mp.sqrt(3))/mp.sqrt(3))<mp.mpf('1e-70')
assert abs(norm-mp.pi/(2*mp.sqrt(3)))<mp.mpf('1e-70')
result=dict(status='diagnostic precision agreement, not interval certificates',dps=mp.mp.dps,
            independent_methods='jump/cotangent sums versus interval partition with periodic digamma weights',
            entries=entries,H12_mean=mp.nstr(mean,60),H12_norm2=mp.nstr(norm,60),constant_errors=errors)
out=Path(__file__).with_name('independent_integral_checks.json')
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
