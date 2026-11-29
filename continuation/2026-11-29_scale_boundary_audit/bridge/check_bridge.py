#!/usr/bin/env python3
"""Exact finite controls for scale/group bridge and a scoped countermodel."""
from __future__ import annotations
from fractions import Fraction as F
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path
import hashlib,json,math

HERE=Path(__file__).resolve().parent

@lru_cache(None)
def fac(n):
    out={};p=2
    while p*p<=n:
        while n%p==0:out[p]=out.get(p,0)+1;n//=p
        p+=1
    if n>1:out[n]=1
    return out

def mu(n):
    a=fac(n)
    return 0 if any(v>1 for v in a.values()) else (-1)**len(a)

def chi(n):return 0 if n%2==0 else (1 if n%4==1 else -1)
def arith(n):return mu(n)*chi(n)
def wave(t):return 1-2*int(math.floor(t)%4 in (1,2))
def divisors(n):return [d for d in range(1,n+1) if n%d==0]
def lv(x):
    x=F(x);out={p:F(v) for p,v in fac(x.numerator).items()}
    for p,v in fac(x.denominator).items():out[p]=out.get(p,F())-v
    return {p:c for p,c in out.items() if c}
def lin(*terms):
    out={}
    for scalar,vec in terms:
        for p,c in vec.items():out[p]=out.get(p,F())+scalar*c
    return {p:c for p,c in out.items() if c}
def H(V,X):
    X=F(X)
    return lin(*[(F(mu(n),n),lv(X/n)) for n in range(1,math.floor(X)+1) if math.gcd(n,V)==1 and mu(n)])
def P(D,t,center=False):
    return lin(*[(F(arith(n),n)*(wave(n*t)-(1 if center else 0)),lv(F(D,n))) for n in range(1,D+1) if arith(n)])
def Vq(q,t):return sum(mu(d)*chi(d)*wave(d*t) for d in divisors(q))
def group_increment(D,t):
    return lin(*[(F(Vq(q,t)-Vq(q,F()),q),lin((1,H(2*q,F(2*D,q))),(-1,H(2*q,F(D,q)))))
        for q in range(1,2*D+1,2) if mu(q)])
def B(D,k):return lin(*[(mu(n),lv(F(D,n))) for n in divisors(k) if n<=D and mu(n)])

def require(ok,msg):
    if not ok:raise AssertionError(msg)

# Rational intervals: arithmetic uses Fraction throughout.
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    z=[x*y for x in a for y in b];return min(z),max(z)
def div(a,b):
    require(not(b[0]<=0<=b[1]),'division interval contains zero')
    return mul(a,(1/b[1],1/b[0]))
def scale(a,s):return mul(a,(F(s),F(s)))
def square(a):
    if a[0]>=0:return a[0]**2,a[1]**2
    if a[1]<=0:return a[1]**2,a[0]**2
    return F(),max(a[0]**2,a[1]**2)
def atan_recip(n,N):
    s=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(N)),F())
    nextterm=F((-1)**N,(2*N+1)*n**(2*N+1))
    return min(s,s+nextterm),max(s,s+nextterm)
PI=sub(scale(atan_recip(5,85),16),scale(atan_recip(239,30),4))
logterms=90
logs=sum((F(2,(2*j+1)*3**(2*j+1)) for j in range(logterms)),F())
logtail=F(9,4*(2*logterms+1)*3**(2*logterms+1))
LOG2=(logs,logs+logtail)
root_scale=10**70;root_floor=math.isqrt(2*root_scale**2)
SQRT2=(F(root_floor,root_scale),F(root_floor+1,root_scale))
require(SQRT2[0]**2<=2<SQRT2[1]**2,'sqrt root enclosure')
require(LOG2[1]<F(7,10),'log2 elementary upper')
require(F(7,5)<SQRT2[0] and SQRT2[1]<F(10,7),'sqrt2 elementary envelope')
require(PI[0]>3 and PI[1]<F(22,7),'pi elementary envelope')


def gram(m,n):return F(chi(m*n)*math.gcd(m,n)**2,m*n)
def period_inner(a,b):return sum((x*y*gram(m,n) for m,x in a.items() for n,y in b.items()),F())
def phase_quadratic(a,b,D):
    left,right=F(1,2*D),F(3,2*D)
    endpoints={left,right}
    for n in set(a)|set(b):
        for k in range(max(1,math.floor(n*left)),math.ceil(n*right)+1):
            point=F(k,n)
            if k%2 and left<point<right:endpoints.add(point)
    endpoints=sorted(endpoints);aa=ab=bb=F()
    for l,r in zip(endpoints,endpoints[1:]):
        t=(l+r)/2
        va=sum(x*(wave(n*t)-1) for n,x in a.items())
        vb=sum(x*(wave(n*t)-1) for n,x in b.items())
        weight=(1/l-1/r)/4
        aa+=weight*va*va;ab+=weight*va*vb;bb+=weight*vb*vb
    return aa,ab,bb

def serialize(q):return {'numerator':str(q.numerator),'denominator':str(q.denominator)}
def interval(a):return {'lower':serialize(a[0]),'upper':serialize(a[1])}
def decimal(q):
    with localcontext() as c:
        c.prec=28
        return str(Decimal(q.numerator)/Decimal(q.denominator))

def main():
    counts={'group_increment_log_vectors':0,'triangular_second_difference_log_vectors':0,
            'low_residual_frequency_log_vectors':0,'centered_scale_telescope_log_vectors':0,
            'fixed_denominator_telescope_log_vectors':0,'countermodel_period_gram_bounds':0,
            'countermodel_low_frequency_cases':0,'countermodel_plateau_cases':0,
            'countermodel_band_energy_cases':0,'countermodel_interval_cases':0,
            'drift_sum_cases':0,'coherent_countermodel_steps':0}
    for D in list(range(2,25))+[30,40,64]:
        pts={F(),F(1,2*D),F(1,D),F(3,2*D),F(1),F(4,3),F(3)}
        pts.update(F(k,2*D+1) for k in range(1,10))
        for t in sorted(pts):
            inc=lin((1,P(2*D,t,True)),(-1,P(D,t,True)))
            require(inc==group_increment(D,t),'centered group increment')
            counts['group_increment_log_vectors']+=1
            second=lin((1,P(4*D,t)),(-2,P(2*D,t)),(1,P(D,t)))
            tent=lin(*[(F(arith(n),n)*wave(n*t),
                 lv(F(n,D)) if n<=2*D else lv(F(4*D,n)))
                 for n in range(D+1,4*D+1) if arith(n)])
            require(second==tent,'second difference arithmetic tent')
            counts['triangular_second_difference_log_vectors']+=1
            # The A0-A0(0) factor is an independent formal symbol;
            # its log coefficient also telescopes exactly.
            incsum=lin(*[(1,P((2**(j+1))*D,t,True)) for j in range(3)],
                       *[(-1,P((2**j)*D,t,True)) for j in range(3)])
            require(incsum==lin((1,P(8*D,t,True)),(-1,P(D,t,True))),'centered point telescope')
            require(lin(*[(1,lv(2)) for _ in range(3)])==lv(8),'harmonic telescope')
            counts['centered_scale_telescope_log_vectors']+=1
        for k in range(1,D+1,2):
            delta=lin((1,B(2*D,k)),(-1,B(D,k)))
            require(delta==(lv(2) if k==1 else {}),'residual low frequency')
            counts['low_residual_frequency_log_vectors']+=1
        for q in range(1,2*D+1,2):
            if not mu(q):continue
            telescoped=lin(*[(1,H(2*q,F((2**(j+1))*D,q))) for j in range(4)],
                           *[(-1,H(2*q,F((2**j)*D,q))) for j in range(4)])
            require(telescoped==lin((1,H(2*q,F(16*D,q))),(-1,H(2*q,F(D,q)))),'fixed q telescope')
            counts['fixed_denominator_telescope_log_vectors']+=1
    certificates=[]
    for D in [4,5,8,10,15,24,30,40,64,100,128]:
        Q={n:F(1,D) for n in range(D+1,2*D+1) if n%2}
        H2={n:F(arith(n),n) for n in range(1,2*D+1) if arith(n)}
        z=sum(Q.values());qenergy=period_inner(Q,Q)
        require(qenergy<=F(44,D),'period Q bound')
        counts['countermodel_period_gram_bounds']+=1
        for k in range(1,D+1):
            freq=sum((x*F(chi(k//n)*n,k) for n,x in Q.items() if k%n==0),F())
            require(freq==0,'low mode gap Q')
            counts['countermodel_low_frequency_cases']+=1
        for t in [F(),F(1,4*D),F(1,2*D)-F(1,1000*D),F(1,D),F(5,4*D),F(3,2*D)-F(1,1000*D)]:
            val=sum(x*wave(n*t) for n,x in Q.items())
            require(val==(z if t<F(1,2*D) else -z),'Q plateau')
            counts['countermodel_plateau_cases']+=1
        band=z*z*D/3
        require(band>=F(D,48),'Q band lower')
        counts['countermodel_band_energy_cases']+=1
        aa,ab,bb=phase_quadratic(H2,Q,D)
        require(aa>=0 and bb>=band and aa*bb>=ab*ab,'phase quadratic PSD')
        # Exact parallelogram: half-sum of plus/minus energies is aa*h²+bb/1024.
        require(bb/F(1024)>=F(D,49152),'countermodel phase lower certificate')
        pa,pb,pc=period_inner(H2,H2),period_inner(H2,Q),qenergy
        highpart=sub((pa,pa),div((F(8),F(8)),square(PI)))
        threshold=scale(sub((F(3,2),F(3,2)),SQRT2),F(44,D))
        residuals={};energies={}
        for sigma in [-1,1]:
            residual=add(add(mul(square(LOG2),highpart),scale(LOG2,F(sigma,16)*pb)),(pc/F(1024),pc/F(1024)))
            energy=add(add(scale(square(LOG2),aa),scale(LOG2,F(sigma,16)*ab)),(bb/F(1024),bb/F(1024)))
            require(residual[0]>=0 and residual[1]<threshold[0],'mock remainder bound')
            require(energy[0]>=0,'mock energy positivity')
            residuals[str(sigma)]=interval(residual);energies[str(sigma)]=interval(energy)
            counts['countermodel_interval_cases']+=1
        enlo={s:F(int(energies[str(s)]['lower']['numerator']),int(energies[str(s)]['lower']['denominator'])) for s in [-1,1]}
        chosen=max(enlo,key=enlo.get)
        require(enlo[chosen]>=F(D,49152),'some mock phase energy grows')
        certificates.append({'D':D,'Q_period_energy':serialize(qenergy),'Q_plateau':serialize(z),
            'Q_band_energy':serialize(band),'mock_remainder_threshold':interval(threshold),
            'mock_remainder_intervals':residuals,'mock_phase_energy_intervals':energies,
            'selected_sign':chosen,'selected_energy_lower_decimal':decimal(enlo[chosen]),
            'required_linear_lower':serialize(F(D,49152))})
    for T0 in [F(1),F(10),F(25,2)]:
        for h in [F(1,2),F(2,3),F(7,10)]:
            for N in [1,2,3,10,100]:
                TN=T0+N*h
                require(sum((T0+n*h for n in range(N)),F())==(TN*TN-T0*T0)/(2*h)-(TN-T0)/2,'drift sum formula')
                counts['drift_sum_cases']+=1
    coherent=[]
    D=4
    Aold={n:F(2*arith(n),n) for n in range(1,D+1) if arith(n)}
    Bold={}
    for index in range(6):
        H2={n:F(arith(n),n) for n in range(1,2*D+1) if arith(n)}
        Q={n:F(1,D) for n in range(D+1,2*D+1) if n%2}
        Anext={n:Aold.get(n,F())+H2.get(n,F()) for n in set(Aold)|set(H2)}
        candidates={}
        for sigma in [-1,1]:
            Bnext={n:Bold.get(n,F())+F(sigma,32)*Q.get(n,F()) for n in set(Bold)|set(Q)}
            aa,ab,bb=phase_quadratic(Anext,Bnext,D)
            energy=add(add(scale(square(LOG2),aa),scale(LOG2,2*ab)),(bb,bb))
            candidates[sigma]=(Bnext,energy)
        selected=max(candidates,key=lambda s:candidates[s][1][0])
        Bnext,energy=candidates[selected]
        require(energy[0]>=F(D,49152),'coherent endpoint phase growth')
        coherent.append({'old_D':D,'new_D':2*D,'selected_sign':selected,
            'test_window':[serialize(F(1,2*D)),serialize(F(3,2*D))],
            'unnormalized_endpoint_energy':interval(energy),
            'required_linear_lower':serialize(F(D,49152))})
        counts['coherent_countermodel_steps']+=1
        Aold,Bold=Anext,Bnext;D*=2
    report={'status':'PASSED_EXACT_FINITE_CONTROLS','arithmetic':'Fraction log-vectors and exact outward rational intervals',
        'counts':counts,'constant_enclosures':{'pi':interval(PI),'log2':interval(LOG2),'sqrt2':interval(SQRT2)},
        'countermodel_certificates':certificates,'coherent_countermodel_certificates':coherent,
        'countermodels_preserve_original_coefficients':False,
        'countermodels_refute_original_target':False,
        'original_user_archive_verified':False,
        'all_D_analytic_theorems_machine_verified':False,
        'bounded_phase_zero_subsequence_proved':False,
        'new_lean_theorems_verified':False,
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'expectations_sha256':hashlib.sha256((HERE/'EXPECTATIONS.md').read_bytes()).hexdigest()}
    (HERE/'bridge_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':report['status'],'counts':counts,'certificate_D':[c['D'] for c in certificates]}))

if __name__=='__main__':main()
