#!/usr/bin/env python3
"""Finite full-Gram solves for scaling twins and two nested grids."""
import sys
sys.dont_write_bytecode=True
import os
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import argparse,hashlib,json,resource,time,platform
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits,threadpool_info
import fft_gram_solver as core
from blocked_native import NativeBLAS

HERE=Path(__file__).resolve().parent
LD=np.longdouble

def serial(x):return str(LD(x))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def upper_hash(A):
    h=hashlib.sha256()
    for j in range(1,len(A)):h.update(memoryview(A[:j,j]))
    return h.hexdigest()
def mark(phase,**kw):print(json.dumps({'phase':phase,**kw}),flush=True)
def matvec(A,diag,x,threads):
    # Original C kernel deliberately accepts exactly two RHS per call.
    result=np.empty_like(x)
    for j in range(0,x.shape[1],2):result[:,j:j+2]=core.original_matvec(A,diag,x[:,j:j+2],threads)
    return result

def twin_record(label,lam,b,x,base_x,delta):
    rhs=lam*b
    direct=LD(1)-np.dot(rhs,x)
    working=LD(1)-lam*lam*(LD(1)-delta)
    expanded=(LD(1)-lam*lam)+lam*lam*delta
    lam64=float(lam);delta64=float(delta)
    variants={
        'working_longdouble_identity':working,
        'working_longdouble_expanded':expanded,
        'binary64_identity':1.0-lam64*lam64*(1.0-delta64),
        'binary64_expanded':(1.0-lam64*lam64)+lam64*lam64*delta64,
    }
    direct64=float(direct)
    return {'label':label,'lambda_working_longdouble':serial(lam),'lambda_binary64_hex':lam64.hex(),
        'lambda_binary64_integer_ratio':list(lam64.as_integer_ratio()),
        'delta_direct_longdouble':serial(direct),'delta_direct_binary64_hex':direct64.hex(),
        'delta_direct_print17':format(direct64,'.17g'),
        'delta_direct_print_longdouble':np.format_float_scientific(direct,precision=20,unique=False),
        'max_coefficient_difference_from_scaled_base':serial(np.max(np.abs(x-lam*base_x))),
        'variants':{key:{'value':serial(value),'raw_longdouble_difference':serial(direct-LD(value)),
            'binary64_hex':float(value).hex(),'same_binary64_bits':direct64.hex()==float(value).hex(),
            'print17':format(float(value),'.17g'),'same_print17':format(direct64,'.17g')==format(float(value),'.17g'),
            'same_longdouble_print':np.format_float_scientific(direct,precision=20,unique=False)==
                                   np.format_float_scientific(LD(value),precision=20,unique=False)}
            for key,value in variants.items()}}

def increment_statistics(c,b,h,Ac,coarse,result,N,k):
    coords=np.arange(1,N+1,dtype=LD)/N
    tau=max(LD('1e-12'),LD('1e-10')*np.max(np.abs(c)))
    pos=np.maximum(c,0);neg=np.maximum(-c,0);ab=np.abs(c);l1=np.sum(ab,dtype=LD)
    inner=np.dot(b,c);explicit=core.PI/4*np.sum(c*coords,dtype=LD)
    norm=np.dot(c,Ac);hdot=np.dot(h,c)
    eta_drop=LD(coarse['eta'])-LD(result['eta']);eps_drop=LD(coarse['epsilon'])-LD(result['epsilon'])
    bins=[]
    ids=(10*np.arange(1,N+1,dtype=np.int64)-1)//N
    for j in range(10):
        m=ids==j
        bins.append({'right_closed_interval':[j/10,(j+1)/10],'count':int(m.sum()),
            'positive_L1':serial(pos[m].sum(dtype=LD)),'negative_L1':serial(neg[m].sum(dtype=LD)),
            'absolute_L1_fraction':serial(ab[m].sum(dtype=LD)/l1),
            'signed_b_dot_c':serial(np.dot(b[m],c[m]))})
    probabilities=[0,.01,.05,.25,.5,.75,.95,.99,1]
    quantiles={str(p):serial(v) for p,v in zip(probabilities,np.quantile(c,np.array(probabilities,dtype=LD)))}
    aq={str(p):serial(v) for p,v in zip(probabilities,np.quantile(ab,np.array(probabilities,dtype=LD)))}
    cumulative=np.cumsum(ab,dtype=LD)
    weighted={str(p):serial(coords[min(int(np.searchsorted(cumulative,LD(str(p))*l1)),N-1)]) for p in [.1,.25,.5,.75,.9]}
    return {'status':'вычислено; descriptive diagnostic, no mechanistic conclusion','grh_proved':False,
        'k':k,'N_coarse':N//2,'N_fine':N,'basis':'G_(i/N_fine), i=1..N_fine',
        'coefficient_precision':'longdouble decimal strings; underlying Gram float64; not certified digits',
        'coefficients':[serial(v) for v in c],
        'checks':{'b_dot_c':serial(inner),'pi_over4_weighted_sum':serial(explicit),'eta_drop':serial(eta_drop),
            'b_dot_c_minus_eta_drop':serial(inner-eta_drop),'weighted_sum_minus_b_dot_c':serial(explicit-inner),
            'norm2_cAc':serial(norm),'h_dot_c':serial(hdot),'epsilon_drop':serial(eps_drop),
            'norm2_minus_epsilon_drop':serial(norm-eps_drop),'h_dot_c_minus_epsilon_drop':serial(hdot-eps_drop),
            'max_coarse_basis_orthogonality':serial(np.max(np.abs(Ac[1::2])))},
        'signs':{'nearzero_tolerance':serial(tau),'positive_fraction':float(np.mean(c>tau)),
            'negative_fraction':float(np.mean(c<-tau)),'nearzero_fraction':float(np.mean(ab<=tau)),
            'raw_positive_fraction':float(np.mean(c>0)),'raw_negative_fraction':float(np.mean(c<0)),
            'raw_zero_fraction':float(np.mean(c==0))},
        'L1':{'positive':serial(pos.sum(dtype=LD)),'negative':serial(neg.sum(dtype=LD)),
            'total':serial(l1),'positive_fraction':serial(pos.sum(dtype=LD)/l1)},
        'coordinate_bins':bins,'coefficient_quantiles':quantiles,'absolute_coefficient_quantiles':aq,
        'absolute_mass_coordinate_quantiles':weighted}

def main():
    p=argparse.ArgumentParser();p.add_argument('--family',choices=['dyadic','ratio3'],required=True)
    p.add_argument('--k',type=int,required=True);p.add_argument('--threads',type=int,default=4)
    a=p.parse_args();N=3*2**a.k if a.family=='dyadic' else 3**(a.k+1)
    if N>24576:raise SystemExit('Outside authorized resource plan')
    outdir=HERE/a.family;outdir.mkdir(exist_ok=True)
    output=outdir/f'level_k{a.k:02d}_N{N}.json'
    if output.exists():raise SystemExit('Existing level result; refusing overwrite')
    started=time.monotonic();mark('begin',family=a.family,k=a.k,N=N)
    A,gen=core.build_gram(N,workers=a.threads if N>=192 else 1)
    before=upper_hash(A);diag=np.diag(A).copy()
    b=core.PI*np.arange(1,N+1,dtype=LD)/(4*N);h=core.cross_vector(N,a.threads)
    labels=['projection_1','projection_H12'];columns=[b,h];lams=[]
    if a.family=='dyadic':
        lams=[('lambda_9_10_longdouble',LD(9)/10),('lambda_1_3_longdouble',LD(1)/3),
              ('lambda_9_10_binary64',LD(float(.9))),('lambda_1_3_binary64',LD(float(1/3)))]
        labels += [key for key,_ in lams];columns += [lam*b for _,lam in lams]
    rhs=np.column_stack(columns)
    t=time.monotonic();pointer=A.ctypes.data
    with threadpool_limits(limits=a.threads,user_api='blas'):
        libs=threadpool_info();native=NativeBLAS()
        native.cholesky(A,block=min(512,N),progress=lambda done,total:mark('factor',done=done,N=total) if N>=6144 else None)
        # All columns are solved, never constructed by scaling a solution.
        x=np.asarray(native.solve(A,rhs,block=min(512,N)),dtype=LD,order='C')
    factor_seconds=time.monotonic()-t
    assert A.ctypes.data==pointer and upper_hash(A)==before
    residuals=[]
    for iteration in range(3):
        r=rhs-matvec(A,diag,x,a.threads)
        residuals.append({'iteration':iteration,'maximum_absolute_by_rhs':[serial(v) for v in np.max(np.abs(r),axis=0)]})
        if iteration<2:
            with threadpool_limits(limits=a.threads,user_api='blas'):
                x+=np.asarray(native.solve(A,r,block=min(512,N)),dtype=LD)
    delta=LD(1)-np.dot(b,x[:,0]);epsilon=core.PI/(2*np.sqrt(LD(3)))-np.dot(h,x[:,1])
    eta=np.log(LD(2)+np.sqrt(LD(3)))/np.sqrt(LD(3))-np.dot(b,x[:,1])
    result={'status':'вычислено; finite diagnostic, not interval certified','grh_proved':False,
        'family':a.family,'k':a.k,'N':N,'delta':serial(delta),'epsilon':serial(epsilon),'eta':serial(eta),
        'cos2_q_r':serial(eta*eta/(delta*epsilon)),
        'coefficient_precision':'longdouble decimal strings; matrix float64; not certified digits',
        'coefficients':{name:[serial(v) for v in x[:,j]] for j,name in enumerate(labels)},
        'twins':[twin_record(key,lam,b,x[:,j+2],x[:,0],delta) for j,(key,lam) in enumerate(lams)],
        'residuals':residuals,'generator':gen,'factorization_and_initial_solve_seconds':factor_seconds,
        'strict_upper_sha256':before,'strict_upper_bitwise_preserved':True,
        'peak_parent_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'workers':a.threads if N>=192 else 1,'blas_threads':a.threads,'block_size':min(512,N),
        'blas_libraries':libs,'platform':platform.platform(),'python':sys.version,
        'longdouble_mantissa_bits':np.finfo(LD).nmant,
        'source_sha256':{q.name:sha(q) for q in [Path(__file__),HERE/'fft_gram_solver.py',HERE/'blocked_native.py',
                                               HERE/'independent_kernels.cpp',HERE/'independent_kernels.so']}}
    if a.family=='dyadic' and 4<=a.k<=11:
        coarse=json.loads((outdir/f'level_k{a.k-1:02d}_N{N//2}.json').read_text())
        c=x[:,1].copy();c[1::2]-=np.array(coarse['coefficients']['projection_H12'],dtype=LD)
        Ac=matvec(A,diag,np.column_stack([c,np.zeros(N,dtype=LD)]),a.threads)[:,0]
        inc=increment_statistics(c,b,h,Ac,coarse,result,N,a.k-1)
        inc['source_sha256']=result['source_sha256']
        incdir=HERE/'coefficients';incdir.mkdir(exist_ok=True)
        (incdir/f'increment_k{a.k-1:02d}.json').write_text(json.dumps(inc,indent=2)+'\n')
    result['elapsed_seconds']=time.monotonic()-started
    output.write_text(json.dumps(result,indent=2)+'\n')
    mark('saved',file=str(output.relative_to(HERE)),delta=serial(delta),epsilon=serial(epsilon),eta=serial(eta),seconds=result['elapsed_seconds'])

if __name__=='__main__':main()
