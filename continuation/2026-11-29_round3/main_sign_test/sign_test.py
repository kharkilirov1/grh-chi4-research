#!/usr/bin/env python3
"""Complete L2 pairing through periodic primitives, with explicit analytic tail.

All reported projections remain floating point diagnostics. The finite primitive
sum is completed by periodic Bernoulli/Hurwitz-zeta tails, not a cutoff in x.
The analytic expansion remainder is bounded; this does NOT enclose errors of
the imported floating-point Gram solves or floating special functions.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse, ctypes, hashlib, json, math, platform, time
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.special import zeta

HERE=Path(__file__).resolve().parent
ROUND2=HERE.parents[1]/'2026-11-29_round2'/'numerics'/'dyadic'
if (HERE.parent/'inputs'/'dyadic').exists():
    ROUND2=HERE.parent/'inputs'/'dyadic'
LD=np.longdouble
P=ctypes.c_void_p
LIB=ctypes.CDLL(str(HERE/'periodic_pairing.so'))
LIB.primitive_grid.argtypes=[ctypes.c_int64,ctypes.c_int64,P,P,ctypes.c_int]
LIB.periodic_coefficients.argtypes=[ctypes.c_int64,ctypes.c_int,P,P,P,ctypes.c_int]

def ptr(a): return a.ctypes.data_as(P)
def fmt(x): return np.format_float_scientific(LD(x),precision=21,unique=False)

def mobius(n):
    mu=np.ones(n+1,dtype=np.int8);prime=np.ones(n+1,dtype=bool)
    prime[:2]=False
    for p in range(2,n+1):
        if prime[p]:
            prime[2*p::p]=False;mu[p::p]*=-1
            if p*p<=n:mu[p*p::p*p]=0
    mu[0]=0
    return mu

def load_increment(k):
    ps=[next(ROUND2.glob(f'level_k{j:02d}_*.json')) for j in (k,k+1)]
    rows=[json.loads(p.read_text()) for p in ps]
    n=rows[1]['N']; assert n==2*rows[0]['N']
    c=np.array(rows[1]['coefficients']['projection_1'],dtype=LD)
    c[1::2]-=np.array(rows[0]['coefficients']['projection_1'],dtype=LD)
    return n,c,rows,ps

def bernoulli_periods(n,order):
    mp.mp.dps=70;L=4*n
    r=np.arange(L,dtype=np.int64)
    x=((r-n)%L).astype(LD)/L;y=((r-3*n)%L).astype(LD)/L
    out=np.empty((order,L),dtype=LD)
    for j in range(1,order+1):
        m=j+1
        co=[LD(str(mp.binomial(m,k)*mp.bernoulli(m-k))) for k in range(m+1)]
        a=np.polynomial.polynomial.polyval(x,co)
        b=np.polynomial.polynomial.polyval(y,co)
        out[j-1]=LD(4)**j/LD(j+1)*(a-b)
    return out

def analytic_remainder_bound(n,c,d,T,order):
    # Q_order is the centered order-th periodic primitive of S4-1/2.
    # |Q_order| <= 4^order*4*zeta(order+1)/(2*pi)^(order+1).
    # Integration by parts leaves (order+1)! int Q_order/t^(order+2).
    # After summing m>M, use sum m^(-order-1)<=M^(-order)/order.
    M=T//d
    i=np.arange(1,n+1,dtype=LD)
    Q=mp.mpf(4)**order*4*mp.zeta(order+1)/(2*mp.pi)**(order+1)
    weighted=np.sum(np.abs(c)/i**order,dtype=LD)
    return LD(str(mp.factorial(order)*Q))*weighted*(LD(n)/M)**order/(LD(d)**(order+1)*order)

def pairings(n,c,ds,Tfactor=64,order=16,threads=3,save=None):
    if not (1 <= order <= 32) or threads < 1 or Tfactor < 8:
        raise ValueError('Require 1<=order<=32, threads>=1 and Tfactor>=8')
    t0=time.monotonic();T=Tfactor*n;L=4*n
    W=np.zeros(T+1,dtype=LD)
    LIB.primitive_grid(n,T,ptr(c),ptr(W),threads)
    print(json.dumps({'stage':'primitives','N':n,'T':T,'seconds':time.monotonic()-t0}),flush=True)
    A=bernoulli_periods(n,order)
    C=np.zeros_like(A)
    LIB.periodic_coefficients(n,order,ptr(c),ptr(A),ptr(C),threads)
    vals=np.zeros(len(ds),dtype=LD);finite=np.zeros_like(vals);tail0=np.zeros_like(vals)
    ms=T//ds
    mp.mp.dps=60
    for t,d in enumerate(ds):
        m=np.arange(1,ms[t]+1,2,dtype=np.int64)
        chi=np.where(m%4==1,1,-1)
        finite[t]=np.sum(chi*W[d*m],dtype=LD)
        first=int(ms[t])+1
        if first%2==0:first+=1
        chi_first=1 if first%4==1 else -1
        beta_tail=chi_first*(mp.digamma(mp.mpf(first)/4+mp.mpf('.5'))-mp.digamma(mp.mpf(first)/4))/4
        tail0[t]=np.sum(c,dtype=LD)*LD(str(beta_tail))/(2*d)
    vals[:]=finite+tail0
    s=np.arange(1,L,2,dtype=np.int64)
    chi_s=np.where(s%4==1,1,-1).astype(LD)
    for M in np.unique(ms):
        indices=np.flatnonzero(ms==M)
        shifts=np.maximum(0,(int(M)-s)//L+1)
        args=s.astype(np.float64)/L+shifts
        zz=np.array([zeta(j+1,args) for j in range(1,order+1)],dtype=LD)
        for begin in range(0,len(indices),128):
            ii=indices[begin:begin+128];dd=ds[ii]
            residues=dd[:,None]*s[None,:]%L
            for j in range(1,order+1):
                sums=np.sum(C[j-1,residues]*(chi_s*zz[j-1])[None,:],axis=1,dtype=LD)
                vals[ii]+=sums/(LD(n)*(4*dd.astype(LD))**(j+1))
    if save:
        np.savez_compressed(save,ds=ds,e=vals,finite=finite,constant_tail=tail0,c=c,
                            period_coefficients=C,primitive_W=W,T=T,order=order)
    bounds=[analytic_remainder_bound(n,c,int(d),T,order) for d in ds]
    return vals,np.array(bounds,dtype=LD),{'seconds':time.monotonic()-t0,'T':T,'order':order,
                                         'max_analytic_series_remainder':fmt(max(bounds))}

def one_k(k,tfactor,order,threads,check):
    start=time.monotonic();n,c,states,paths=load_increment(k);N=n//2;Dmax=16*N
    mu=mobius(Dmax)
    ds=np.array([d for d in range(1,Dmax+1,2) if mu[d]],dtype=np.int64)
    e,rem,info=pairings(n,c,ds,tfactor,order,threads,HERE/f'pairings_k{k:02d}.npz')
    raw=e.copy()
    exact_zero=np.array([N%int(d)==0 for d in ds])
    e[exact_zero]=0 # G_(1/d) in the coarse space; exact projection orthogonality.
    signs=mu[ds]*np.where(ds%4==1,1,-1)
    window=(4*ds>=N)&(ds<=4*N)
    neg=(signs*e<0)&window
    de=LD(states[0]['delta'])-LD(states[1]['delta'])
    out={'status':'вычислено; diagnostic floating projections, explicit analytic pairing tail',
         'grh_proved':False,'k':k,'N':N,'next_N':n,
         'input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
         'delta_drop':fmt(de),'target_mean_from_coefficients':fmt(np.sum(c*np.arange(1,n+1,dtype=LD)*LD(str(mp.pi))/(4*n))),
         'max_structural_zero_raw':fmt(max(np.abs(raw[exact_zero]),default=LD(0))),
         'window':{'range':[N/4,4*N],'odd_squarefree_count':int(window.sum()),
                   'nonnegative_count':int(np.sum(window&~neg)), 'negative_count':int(neg.sum()),
                   'nonnegative_fraction':float(np.sum(window&~neg)/window.sum()),
                   'total_absolute_mass':fmt(np.sum(np.abs(e[window]),dtype=LD)),
                   'negative_absolute_mass':fmt(np.sum(np.abs(e[neg]),dtype=LD)),
                   'negative_absolute_mass_fraction':float(np.sum(np.abs(e[neg]))/np.sum(np.abs(e[window]))),
                   'minimum_nonzero_absolute_pairing':fmt(np.min(np.abs(e[window&~exact_zero]))),
                   'strongest_negative_d':int(ds[window][np.argmin((signs*e)[window])]),
                   'strongest_negative_signed_pairing':fmt(np.min((signs*e)[window]))},
         'truncations':[], 'method':info, 'rows':[]}
    for D in (N,4*N,16*N):
        total=np.sum((signs*e)[ds<=D],dtype=LD);res=de-total
        out['truncations'].append({'D':D,'sum_mu_chi4_e':fmt(total),'delta_drop_minus_sum':fmt(res),
                                   'residual_fraction_of_delta_drop':float(res/de)})
    for t,d in enumerate(ds):
        out['rows'].append({'d':int(d),'mu':int(mu[d]),'chi4':int(1 if d%4==1 else -1),
             'e':fmt(e[t]),'raw_e':fmt(raw[t]),'mu_chi4_e':fmt(signs[t]*e[t]),
             'in_window':bool(window[t]),'structural_zero':bool(exact_zero[t]),
             'analytic_pairing_series_remainder_bound':fmt(rem[t])})
    if check:
        e2,b2,i2=pairings(n,c,ds,32,12,threads)
        out['independent_truncation_check']={'T_factor':32,'order':12,'max_difference':fmt(np.max(abs(e2-raw))),
                            'analytic_remainder_bound':fmt(np.max(b2)),
                            'window_sign_disagreements':int(np.sum(np.sign(e2[window])!=np.sign(raw[window])))}
    out['elapsed_seconds']=time.monotonic()-start
    (HERE/f'sign_test_k{k:02d}.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({x:out[x] for x in ['k','N','window','truncations','method','elapsed_seconds']},ensure_ascii=False),flush=True)
    return {key:value for key,value in out.items() if key!='rows'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--ks',default='3,4,5,6,7,8');ap.add_argument('--threads',type=int,default=3)
    ap.add_argument('--T-factor',type=int,default=64);ap.add_argument('--order',type=int,default=16);ap.add_argument('--check',action='store_true')
    args=ap.parse_args();results=[]
    for k in map(int,args.ks.split(',')):
        results.append(one_k(k,args.T_factor,args.order,args.threads,args.check))
        (HERE/'SIGN_TEST_SUMMARY.json').write_text(json.dumps({'grh_proved':False,'status':'вычислено',
           'platform':platform.platform(),'numpy':np.__version__,'results':results},ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':main()
