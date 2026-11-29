#!/usr/bin/env python3
"""Independent full-Gram verification using multiplicative-group FFTs.

No imported binary Gram table, zero list, asymptotic ansatz, or GRH input.
Finite computations are diagnostics, not interval certificates.
"""
from __future__ import annotations
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse
import ctypes as ct
from functools import lru_cache
import hashlib
import json
import math
import multiprocessing as multiprocessing
from pathlib import Path
import resource
import time
import numpy as np
from scipy import fft
from scipy.linalg.lapack import dpotrf,dpotrs
from threadpoolctl import threadpool_limits,threadpool_info

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
LD=np.longdouble
PI=LD(4)*np.arctan(LD(1))
SPF=None
LIB=ct.CDLL(str(HERE/'independent_kernels.so'))
LIB.modular_powers.argtypes=[ct.c_int64,ct.c_int64,ct.c_int64,ct.POINTER(ct.c_int64)]
LIB.chi12_jump_vector.argtypes=[ct.c_int64,ct.POINTER(ct.c_longdouble),ct.c_int]
LIB.symmetric_matvec_original_upper.argtypes=[ct.c_int64,ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),ct.POINTER(ct.c_longdouble),ct.POINTER(ct.c_longdouble),ct.c_int,ct.c_int]

def initialize(limit):
    global SPF
    SPF=np.zeros(limit+1,dtype=np.int32)
    SPF[1]=1
    for p in range(2,limit+1):
        if not SPF[p]:
            SPF[p]=p
            if p*p<=limit:
                v=SPF[p*p::p]
                v[v==0]=p

def factor(n):
    out=[]
    while n>1:
        p=int(SPF[n]);a=0
        while n%p==0:n//=p;a+=1
        out.append((p,a))
    return out

def divisors(n):
    ds=[1]
    for p,a in factor(n):
        old=ds[:];mul=1
        for _ in range(a):
            mul*=p;ds.extend(d*mul for d in old)
    return ds

@lru_cache(maxsize=4096)
def primitive_root(mod,p):
    phi=mod//p*(p-1)
    # Integer exponents: do not use floating arithmetic in modular decisions.
    tests=[phi//q for q,_ in factor(phi)]
    for g in range(2,mod):
        if g%p and all(pow(g,e,mod)!=1 for e in tests):return g
    raise ValueError(('no primitive root',mod))

def powers(mod,g,count):
    out=np.empty(count,dtype=np.int64)
    LIB.modular_powers(mod,g,count,out.ctypes.data_as(ct.POINTER(ct.c_int64)))
    return out

@lru_cache(maxsize=24)
def group_coordinates(R):
    """CRT ordering of U_R and the cyclic-factor dimensions for FFT."""
    if R==1:return np.array([0],dtype=np.int64),(1,)
    us=np.array([0],dtype=np.int64)
    shape=[]
    for p,a in factor(R):
        mod=p**a
        if p==2:
            if a==1: local=np.array([1],dtype=np.int64);dims=[]
            elif a==2:local=np.array([1,3],dtype=np.int64);dims=[2]
            else:
                order=2**(a-2)
                seq=powers(mod,5,order)
                local=np.concatenate([seq,(-seq)%mod]);dims=[2,order]
        else:
            order=mod//p*(p-1)
            local=powers(mod,primitive_root(mod,p),order);dims=[order]
        co=(R//mod)*pow(R//mod,-1,mod)
        us=((us[:,None]+local[None,:]*co)%R).reshape(-1)
        shape.extend(dims)
    return us,tuple(shape) or (1,)

def unit_fft_function(q):
    """Return all residues of F_(4q), from independent finite group correlations."""
    L=4*q
    units,_=group_coordinates(L)
    signs=np.where(units%4==1,LD(1),LD(-1))
    weights=signs/np.tan(PI*units.astype(LD)/L)
    result=np.zeros(L,dtype=LD)
    max_imag=LD(0)
    for R in divisors(L):
        if R==1:continue
        us,shape=group_coordinates(R)
        bucket=np.zeros(R,dtype=LD)
        np.add.at(bucket,units%R,weights)
        # s_R(u)=S4(4u/R), midpoint values at the two jumps.
        r4=4*us
        sample=((r4>R)&(r4<3*R)).astype(LD)
        sample[(r4==R)|(r4==3*R)]=LD('.5')
        aw=fft.fftn(bucket[us].reshape(shape),workers=1)
        sf=fft.fftn(sample.reshape(shape),workers=1)
        vals=fft.ifftn(np.conj(aw)*sf,workers=1).reshape(-1)
        max_imag=max(max_imag,np.max(np.abs(vals.imag)))
        result[(L//R)*us]=vals.real
    return q,result,max_imag

def build_gram(n,workers=1,progress=True):
    """Build A_N in one Fortran-ordered allocation, never an imported table."""
    started=time.monotonic()
    initialize(4*n)
    pool=None
    if workers>1:
        # Fork before allocating A; workers do not inherit its multi-GiB storage.
        pool=multiprocessing.get_context('fork').Pool(workers)
        rows=pool.imap(unit_fft_function,range(1,n+1),chunksize=4)
    else:rows=map(unit_fft_function,range(1,n+1))
    A=np.zeros((n,n),dtype=np.float64,order='F')
    indices=np.arange(1,n+1,dtype=np.int64)
    scale=PI/(8*n)
    max_imag=LD(0)
    try:
        for q,F,imag in rows:
            v=np.asarray(scale*F[indices%(4*q)],dtype=np.float64)
            max_imag=max(max_imag,imag)
            for d in range(1,n//q+1,2):
                if d%4==1:A[:,q*d-1]+=v
                else:A[:,q*d-1]-=v
            if progress and (q%max(1,n//8)==0 or q==n):
                print(json.dumps({'phase':'FFT Gram','N':n,'q':q,'seconds':time.monotonic()-started}),flush=True)
    finally:
        if pool is not None:pool.close();pool.join()
    # A currently holds pi*H/(4N); add its transpose tile by tile.
    B=256
    for i in range(0,n,B):
        ie=min(n,i+B)
        for j in range(i,n,B):
            je=min(n,j+B)
            block=A[i:ie,j:je]+A[j:je,i:ie].T
            A[i:ie,j:je]=block
            if i!=j:A[j:je,i:ie]=block.T
    expected=np.asarray(PI*indices/(4*n),dtype=np.float64)
    diag_error=float(np.max(np.abs(np.diag(A)-expected)))
    # Indicator identity G_a^2=G_a gives this diagonal exactly.
    A.flat[::n+1]=expected
    return A,dict(seconds=time.monotonic()-started,max_diagonal_error_before_exact_replacement=diag_error,
                  max_fft_imaginary_part=float(max_imag),matrix_bytes=A.nbytes)

def cross_vector(n,threads):
    if n%3:raise ValueError('H12 common period 4N requires 3|N')
    out=np.empty(n,dtype=LD)
    LIB.chi12_jump_vector(n,out.ctypes.data_as(ct.POINTER(ct.c_longdouble)),threads)
    return out

def original_matvec(mixed,diagonal,x,threads):
    x=np.ascontiguousarray(x,dtype=LD)
    y=np.empty_like(x)
    LIB.symmetric_matvec_original_upper(len(x),mixed.ctypes.data_as(ct.POINTER(ct.c_double)),
        diagonal.ctypes.data_as(ct.POINTER(ct.c_double)),x.ctypes.data_as(ct.POINTER(ct.c_longdouble)),
        y.ctypes.data_as(ct.POINTER(ct.c_longdouble)),x.shape[1],threads)
    return y

def solve_level(n,workers=4,blas_threads=4,refinements=2):
    total_start=time.monotonic()
    A,gen=build_gram(n,workers=workers)
    rhs_start=time.monotonic()
    b=PI*np.arange(1,n+1,dtype=LD)/(4*n)
    h=cross_vector(n,workers)
    rhs=np.column_stack([b,h])
    diagonal=np.diag(A).copy()
    rhs_seconds=time.monotonic()-rhs_start
    ptr=A.ctypes.data
    chol_start=time.monotonic()
    with threadpool_limits(limits=blas_threads,user_api='blas'):
        blas_info=threadpool_info()
        factorA,info=dpotrf(A,lower=1,clean=0,overwrite_a=1)
        if info:raise RuntimeError(('POTRF failed',info))
        assert factorA.ctypes.data==ptr,'POTRF made an unexpected full-matrix copy'
        sol,info=dpotrs(factorA,np.asarray(rhs,dtype=np.float64,order='F'),lower=1,overwrite_b=1)
        if info:raise RuntimeError(('POTRS failed',info))
    chol_seconds=time.monotonic()-chol_start
    x=np.asarray(sol,dtype=LD,order='C')
    residual_checks=[]
    for it in range(refinements+1):
        r=rhs-original_matvec(factorA,diagonal,x,workers)
        residual_checks.append({'iteration':it,'max_abs_residual':float(np.max(np.abs(r)))})
        if it<refinements:
            with threadpool_limits(limits=blas_threads,user_api='blas'):
                corr,info=dpotrs(factorA,np.asarray(r,dtype=np.float64,order='F'),lower=1,overwrite_b=1)
            if info:raise RuntimeError(('refinement solve failed',info))
            x+=np.asarray(corr,dtype=LD)
    delta=LD(1)-np.dot(b,x[:,0])
    epsilon=PI/(2*np.sqrt(LD(3)))-np.dot(h,x[:,1])
    eta=np.log(LD(2)+np.sqrt(LD(3)))/np.sqrt(LD(3))-np.dot(b,x[:,1])
    reciprocity=float(abs(np.dot(b,x[:,1])-np.dot(h,x[:,0])))
    pivot_min=float(np.min(np.diag(factorA)[1:]**2*n))
    assert delta>0 and epsilon>0 and eta*eta<delta*epsilon
    result=dict(N=n,status='diagnostic finite full Gram; not an interval certificate',grh_proved=False,
                delta=float(delta),epsilon=float(epsilon),eta=float(eta),
                extended_strings={'delta':str(delta),'epsilon':str(epsilon),'eta':str(eta)},
                cos2_q_r=float(eta*eta/(delta*epsilon)),generator=gen,
                cross_seconds=rhs_seconds,cholesky_seconds=chol_seconds,
                total_seconds=time.monotonic()-total_start,residual_checks=residual_checks,
                mixed_rhs_reciprocity_error=reciprocity,min_N_pivot_sq_jge2=pivot_min,
                in_place_factor_pointer_verified=True,workers=workers,blas_threads=blas_threads,
                peak_parent_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                peak_single_child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                blas_libraries_during_factorization=blas_info,lapack_functions=['dpotrf','dpotrs'],
                longdouble_mantissa_bits=np.finfo(LD).nmant,
                source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (Path(__file__),HERE/'independent_kernels.cpp')})
    del factorA,A
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=96)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--blas-threads',type=int,default=4)
    p.add_argument('--refinements',type=int,default=2)
    p.add_argument('--allow-large',action='store_true')
    p.add_argument('--output')
    a=p.parse_args()
    if a.n>3072 and not a.allow_large:raise SystemExit('Large run requires explicit resource-plan approval flag')
    if a.n>24576:raise SystemExit('This resource plan does not cover N>24576')
    result=solve_level(a.n,a.workers,a.blas_threads,a.refinements)
    out=(HERE/a.output) if a.output else HERE/f'independent_N{a.n}.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
