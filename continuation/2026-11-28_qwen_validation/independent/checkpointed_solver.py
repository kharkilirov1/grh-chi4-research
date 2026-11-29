#!/usr/bin/env python3
"""Instrumented recovery driver; preserves one temporary Gram checkpoint."""
import argparse
import faulthandler
import hashlib
import json
from pathlib import Path
import resource
import time
import numpy as np
from scipy.linalg.lapack import dpotrf,dpotrs
from threadpoolctl import threadpool_limits,threadpool_info
import fft_gram_solver as solver
from blocked_native import NativeBLAS

HERE=Path(__file__).resolve().parent
LD=np.longdouble
faulthandler.enable(all_threads=True)

def phase(name,**extra):
    rss={}
    for row in Path('/proc/self/status').read_text().splitlines():
        if row.startswith(('VmRSS:','VmHWM:')):
            key,value=row.split(':',1);rss[key]=value.strip()
    print(json.dumps({'phase':name,'monotonic':time.monotonic(),**rss,**extra}),flush=True)

def upper_sha256(A):
    digest=hashlib.sha256()
    for j in range(1,A.shape[0]):digest.update(memoryview(A[:j,j]))
    return digest.hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=24576)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--blas-threads',type=int,default=4)
    p.add_argument('--method',choices=['blocked','lapack'],default='blocked')
    p.add_argument('--block',type=int,default=512)
    a=p.parse_args()
    if a.n>24576:raise SystemExit('Resource plan covers at most 24576')
    n=a.n
    checkpoint=HERE/f'TEMP_gram_N{n}.npy'
    metadata=HERE/f'TEMP_gram_N{n}.json'
    started=time.monotonic()
    if checkpoint.exists() and metadata.exists():
        phase('loading Gram checkpoint',N=n)
        A=np.load(checkpoint,allow_pickle=False)
        gen=json.loads(metadata.read_text())['generator']
        checkpoint_mode='loaded'
    else:
        phase('building Gram',N=n)
        A,gen=solver.build_gram(n,a.workers)
        phase('Gram built; writing checkpoint',N=n)
        np.save(checkpoint,A,allow_pickle=False)
        metadata.write_text(json.dumps({'N':n,'generator':gen},indent=2)+'\n')
        checkpoint_mode='created'
    assert A.flags.f_contiguous and A.shape==(n,n) and A.dtype==np.float64
    phase('Gram available',N=n,checkpoint_mode=checkpoint_mode)
    t=time.monotonic()
    b=solver.PI*np.arange(1,n+1,dtype=LD)/(4*n)
    h=solver.cross_vector(n,a.workers)
    rhs=np.column_stack([b,h])
    diagonal=np.diag(A).copy()
    rhs_seconds=time.monotonic()-t
    phase('cross vector complete',seconds=rhs_seconds)
    upper_before=upper_sha256(A)
    phase('original upper hash saved',sha256=upper_before)
    pointer=A.ctypes.data
    t=time.monotonic()
    with threadpool_limits(limits=a.blas_threads,user_api='blas'):
        info_threads=threadpool_info()
        phase('starting factorization',blas_threads=a.blas_threads,method=a.method,block=a.block)
        if a.method=='blocked':
            native=NativeBLAS()
            factorA=native.cholesky(A,block=a.block,
                progress=lambda done,total:phase('blocked Cholesky progress',done=done,N=total))
            assert factorA.ctypes.data==pointer
            phase('factorization complete; starting blocked solve')
            sol=native.solve(factorA,rhs,block=a.block)
        else:
            factorA,info=dpotrf(A,lower=1,clean=0,overwrite_a=1)
            if info:raise RuntimeError(('POTRF failed',info))
            assert factorA.ctypes.data==pointer
            phase('dpotrf complete; starting dpotrs')
            sol,info=dpotrs(factorA,np.asarray(rhs,dtype=np.float64,order='F'),lower=1,overwrite_b=1)
            if info:raise RuntimeError(('POTRS failed',info))
    chol_seconds=time.monotonic()-t
    phase('initial solve complete',seconds=chol_seconds)
    upper_after=upper_sha256(A)
    assert upper_after==upper_before,'Factorization modified the original upper triangle'
    phase('original upper preserved bitwise',sha256=upper_after)
    t=time.monotonic()
    x=np.asarray(sol,dtype=LD,order='C')
    residual_checks=[]
    for it in range(3):
        phase('starting original upper matvec',iteration=it)
        r=rhs-solver.original_matvec(factorA,diagonal,x,a.workers)
        residual_checks.append({'iteration':it,'max_abs_residual':float(np.max(np.abs(r)))})
        phase('residual complete',**residual_checks[-1])
        if it<2:
            with threadpool_limits(limits=a.blas_threads,user_api='blas'):
                if a.method=='blocked':corr=native.solve(factorA,r,block=a.block)
                else:
                    corr,info=dpotrs(factorA,np.asarray(r,dtype=np.float64,order='F'),lower=1,overwrite_b=1)
                    if info:raise RuntimeError(('correction failed',info))
            x+=np.asarray(corr,dtype=LD)
    refinement_seconds=time.monotonic()-t
    delta=LD(1)-np.dot(b,x[:,0])
    epsilon=solver.PI/(2*np.sqrt(LD(3)))-np.dot(h,x[:,1])
    eta=np.log(LD(2)+np.sqrt(LD(3)))/np.sqrt(LD(3))-np.dot(b,x[:,1])
    assert delta>0 and epsilon>0 and eta*eta<delta*epsilon
    result=dict(N=n,status='diagnostic finite full Gram; not an interval certificate',grh_proved=False,
                delta=float(delta),epsilon=float(epsilon),eta=float(eta),
                extended_strings={'delta':str(delta),'epsilon':str(epsilon),'eta':str(eta)},
                cos2_q_r=float(eta*eta/(delta*epsilon)),generator=gen,
                cross_seconds=rhs_seconds,cholesky_seconds=chol_seconds,
                refinement_seconds=refinement_seconds,
                total_seconds=gen['seconds']+rhs_seconds+chol_seconds+refinement_seconds,
                timing_definition='generation + cross + successful solve + refinement; excludes checkpoint I/O and failed attempts',
                current_process_wall_seconds=time.monotonic()-started,
                checkpoint_mode=checkpoint_mode,residual_checks=residual_checks,
                factorization_method=a.method,block_size=a.block,
                strict_upper_sha256_before=upper_before,strict_upper_sha256_after=upper_after,
                mixed_rhs_reciprocity_error=float(abs(np.dot(b,x[:,1])-np.dot(h,x[:,0]))),
                min_N_pivot_sq_jge2=float(np.min(np.diag(factorA)[1:]**2*n)),
                in_place_factor_pointer_verified=True,workers=a.workers,blas_threads=a.blas_threads,
                peak_parent_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                peak_single_child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                blas_libraries_during_factorization=info_threads,
                lapack_functions=['dpotrf (diagonal blocks)'] if a.method=='blocked' else ['dpotrf','dpotrs'],
                native_blas_functions=['cblas_dtrsm','cblas_dsyrk','cblas_dgemm'] if a.method=='blocked' else [],
                longdouble_mantissa_bits=np.finfo(LD).nmant,
                source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               [HERE/'fft_gram_solver.py',HERE/'independent_kernels.cpp',HERE/'blocked_native.py',Path(__file__)]})
    (HERE/f'independent_N{n}.json').write_text(json.dumps(result,indent=2)+'\n')
    phase('result saved',delta=result['delta'],epsilon=result['epsilon'],eta=result['eta'])

if __name__=='__main__':main()
