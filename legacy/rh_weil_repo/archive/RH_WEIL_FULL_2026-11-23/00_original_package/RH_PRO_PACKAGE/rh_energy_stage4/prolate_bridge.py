"""Interval bridge from the rational cosine trial to the exact prolate image."""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import json
import argparse
import time
import mpmath as mp
import certify_continuum as cc

iv=mp.iv


def poly_norm2(p):
    terms=[(k,x) for k,x in enumerate(p) if not (x==0)]
    return sum(x*y*2/(k+l+1) for k,x in terms for l,y in terms if (k+l)%2==0)


def exact_prolate_error(p,c,q,K,T):
    b2=(2*iv.pi*c/q)**2
    e=2-6*p[3]/p[1]
    norm2=poly_norm2(p)
    res=[]
    for k in range(len(p)+2):
        pk=p[k] if k<len(p) else iv.mpf(0)
        pk2=p[k+2] if k+2<len(p) else iv.mpf(0)
        pkm2=p[k-2] if k>=2 else iv.mpf(0)
        res.append((k*(k+1)-e)*pk-(k+2)*(k+1)*pk2+b2*pkm2)
    residual=iv.sqrt(poly_norm2(res)/norm2)
    assert norm2>0 and e+residual<T
    link2=lambda l:iv.mpf((l+1)**2)/((2*l+1)*(2*l+3))
    last=2*K-1
    tail_floor=(2*K+1)*(2*K+2)
    correction=b2*b2*link2(last)*link2(last+1)/(tail_floor-T)
    pivots=[]
    for k in range(K):
        l=2*k+1
        d=l*(l+1)+b2*(link2(l)+link2(l-1))-T
        if k:
            ll=l-2
            d-=b2*b2*link2(ll)*link2(ll+1)/pivots[-1]
        if k==K-1:d-=correction
        assert d>0 or d<0
        pivots.append(d)
    assert sum(1 for x in pivots if x<0)==1
    l2=iv.sqrt(2)*residual/(T-e)
    sup=(1+e+b2)*l2+2*residual
    return dict(e=e,norm2=norm2,residual=residual,T=T,sup=sup)


def character(q,n):
    return (1 if n%4==1 else -1 if n%4==3 else 0) if q==4 else (1 if n%3==1 else -1 if n%3==2 else 0)


def arithmetic_norm2(p,c,q):
    """Exact piecewise exponential integrals, enclosed with intervals.

    On t>=0, write r=e^(2t).  All threshold r values are rational, so sorting
    and active character sums require no floating point decisions.
    """
    active=[n for n in range(1,c+1) if character(q,n)]
    breaks=sorted({Fraction(1),Fraction(c)}|{max(Fraction(n*n,c),Fraction(c,n*n)) for n in active})
    terms=[(k,x*iv.mpf(c)**(-iv.mpf(k)/2)) for k,x in enumerate(p) if not (x==0)]
    total=iv.mpf(0)
    for left,right in zip(breaks,breaks[1:]):
        middle=(left+right)/2
        plus=[n for n in active if n*n*middle<=c]
        minus=[n for n in active if n*n<=c*middle]
        g={}
        for k,x in terms:
            g[2*k+1]=x*sum(character(q,n)*n**k for n in plus)/2
            g[-2*k-1]=x*sum(character(q,n)*n**k for n in minus)/2
        squared=defaultdict(lambda:iv.mpf(0))
        for a,x in g.items():
            for b,y in g.items():squared[a+b]+=x*y
        il,ir=cc.rat(left),cc.rat(right)
        for twice_exponent,coef in squared.items():
            if twice_exponent==0:
                integral=iv.ln(ir/il)/2
            else:
                exponent=iv.mpf(twice_exponent)/2
                integral=(ir**(exponent/2)-il**(exponent/2))/exponent
            total+=2*coef*integral
    assert total>0
    return total,len(breaks)-1


def projection(p,c,q,M):
    L=iv.ln(c)
    terms=[(k,x) for k,x in enumerate(p) if not (x==0)]
    active=[n for n in range(1,c+1) if character(q,n)]
    moments={k:cc.rat(Fraction(sum(character(q,n)*n**k for n in active),c**k)) for k,x in terms}
    result=[]
    for n in range(M+1):
        s=iv.mpc(iv.mpf(1)/2,2*iv.pi*n/L)
        ds=sum(character(q,j)*iv.exp(-s*iv.ln(j)) for j in active)
        full=sum(x/(s+k) for k,x in terms)
        lower=sum(x*moments[k]/(s+k) for k,x in terms)
        mellin=iv.exp(L*s/2)*(ds*full-iv.exp(-L*s)*lower)
        result.append((-1)**n*iv.sqrt(iv.mpf(1 if n==0 else 2)/L)*mellin.real)
    return result


def run(source,T,dps=260,step_bound=0):
    iv.dps=dps
    start=time.monotonic()
    path=Path(source)
    rec=json.loads(path.read_text())
    dat=json.loads(path.with_name(path.stem+'_vectors.json').read_text())
    suffix=f'_step{step_bound}' if step_bound else ''
    cert=json.loads(path.with_name(path.stem+suffix+'_certificate.json').read_text())
    assert cert['status']=='PASS'
    c,q,M,K=[rec[k] for k in ['c','q','M','K']]
    p=[iv.mpf(x) for x in dat['prolate_coeff']]
    pc=exact_prolate_error(p,c,q,K,T)
    print('exact prolate enclosed',c,round(time.monotonic()-start,1),flush=True)
    gnorm2,pieces=arithmetic_norm2(p,c,q)
    x=projection(p,c,q,M)
    xnorm2=sum(a*a for a in x)
    assert xnorm2>0 and xnorm2<gnorm2
    projection_distance=iv.sqrt(2*(1-iv.sqrt(xnorm2/gnorm2)))
    w=[iv.mpf(z) for z in dat['w']]
    wnorm2=sum(a*a for a in w)
    rounding_distance=iv.sqrt(sum((a/iv.sqrt(wnorm2)-b/iv.sqrt(xnorm2))**2 for a,b in zip(w,x)))
    # E is linear. Uniform input error eta gives L2 output error at most
    # eta*c^(3/4)*sqrt(log(c)); symmetrization is a contraction.
    image_error=pc['sup']*iv.mpf(c)**(iv.mpf(3)/4)*iv.sqrt(iv.ln(c))
    assert image_error<iv.sqrt(gnorm2/pc['norm2'])
    normalized_image_error=2*image_error/iv.sqrt(gnorm2/pc['norm2'])
    cosine_distance=cc.rat(Fraction(cert['continuum_distance_upper'][1]))
    distance=cosine_distance+projection_distance+rounding_distance+normalized_image_error
    result=dict(status='PASS',source=path.name,c=c,q=q,M=M,K=K,dps=dps,pieces=pieces,step_bound=step_bound,
        prolate_energy_parameter=cc.outer(pc['e'],35),prolate_second_eigenvalue_lower=T,
        prolate_residual=cc.outer(pc['residual'],180),prolate_uniform_error=cc.outer(pc['sup'],180),
        arithmetic_norm_squared=cc.outer(gnorm2,50),projection_norm_squared=cc.outer(xnorm2,50),
        normalized_projection_error=cc.outer(projection_distance,45),
        rational_trial_rounding_error=cc.outer(rounding_distance,180),
        normalized_prolate_input_error=cc.outer(normalized_image_error,160),
        exact_prolate_to_continuum_minimizer_distance_upper=cc.outer(distance,35),
        scope='normalized symmetrized sharply cut off arithmetic image of the exact first odd PSWF versus the full even-sector Weil ground state',
        seconds=time.monotonic()-start)
    path.with_name(path.stem+suffix+'_prolate_bridge.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('source')
    ap.add_argument('--T',type=int,required=True)
    ap.add_argument('--dps',type=int,default=260)
    ap.add_argument('--step-bound',type=int,default=0)
    run(**vars(ap.parse_args()))
