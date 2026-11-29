#!/usr/bin/env python3
"""Small controls for in-place storage and full mixed-integral evaluation."""
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import mpmath as mp
import numpy as np
from scipy.linalg.lapack import dpotrf,dpotrs
from threadpoolctl import threadpool_limits
import fft_gram_solver as solver

HERE=Path(__file__).resolve().parent

def s4(x):
    r=x.numerator//x.denominator%4
    return int(r in (1,2))

def s12(x):
    return (0,1,1,1,1,0,0,-1,-1,-1,-1,0)[x.numerator//x.denominator%12]

def mp_fraction(x):
    return mp.mpf(x.numerator)/x.denominator

def interval_integral(N,j):
    """Sum all periodic intervals, including the infinite tail by digamma."""
    T=4*N
    points=sorted(set([Fraction(i) for i in range(T+1)]+
                      [Fraction(N*i,j) for i in range(4*j+1)]))
    out=mp.mpf(0)
    for a,b in zip(points,points[1:]):
        mid=(a+b)/2
        val=s4(mid*j/N)*s12(mid)
        if val:
            assert a>0
            out+=val*(mp.digamma(mp_fraction(b)/T)-mp.digamma(mp_fraction(a)/T))/T
    return out

def main():
    # At small N a second matrix is cheap, and permits exact storage checks.
    N=48
    A,_=solver.build_gram(N,workers=1,progress=False)
    original=A.copy()
    diagonal=np.diag(A).copy()
    pointer=A.ctypes.data
    with threadpool_limits(limits=1,user_api='blas'):
        L,info=dpotrf(A,lower=1,clean=0,overwrite_a=1)
    assert info==0 and L.ctypes.data==pointer
    upper=np.triu_indices(N,1)
    assert np.array_equal(L[upper],original[upper])
    lower=np.tril(L)
    reconstruction=float(np.max(np.abs(lower@lower.T-original)))
    rng=np.random.default_rng(20261128)
    x=np.asarray(rng.standard_normal((N,2)),dtype=np.longdouble)
    got=solver.original_matvec(L,diagonal,x,threads=1)
    want=original.astype(np.longdouble)@x
    matvec_error=float(np.max(np.abs(got-want)))
    assert matvec_error<1e-15

    mp.mp.dps=60
    Ncross=6
    h=solver.cross_vector(Ncross,threads=1)
    errors=[abs(mp.mpf(str(h[j-1]))-interval_integral(Ncross,j)) for j in range(1,Ncross+1)]
    # Independent norm from the nonzero intervals of S12, without invoking the
    # analytic closed form in the quadrature itself.
    norm=mp.mpf(0)
    mean=mp.mpf(0)
    for i in range(1,12):
        v=s12(Fraction(2*i+1,2))
        weight=(mp.digamma(mp.mpf(i+1)/12)-mp.digamma(mp.mpf(i)/12))/12
        norm+=v*v*weight
        mean+=v*weight
    exact_norm=mp.pi/(2*mp.sqrt(3))
    exact_mean=mp.log(2+mp.sqrt(3))/mp.sqrt(3)
    results={
        'status':'finite diagnostic controls; not an interval enclosure',
        'N_storage':N,
        'in_place_pointer_unchanged':True,
        'strict_upper_triangle_bitwise_unchanged':True,
        'saved_diagonal_matches_original':bool(np.array_equal(diagonal,np.diag(original))),
        'max_abs_Cholesky_reconstruction_error':reconstruction,
        'max_abs_original_upper_longdouble_matvec_error':matvec_error,
        'N_mixed_integral_control':Ncross,
        'mpmath_decimal_digits':mp.mp.dps,
        'max_abs_jump_vs_full_interval_mpmath_error':str(max(errors)),
        'chi12_squared_norm_full_period_sum':str(norm),
        'chi12_squared_norm_closed_form_error':str(abs(norm-exact_norm)),
        'chi12_mean_full_period_sum':str(mean),
        'chi12_mean_closed_form_error':str(abs(mean-exact_mean)),
        'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                         [Path(__file__),HERE/'fft_gram_solver.py',HERE/'independent_kernels.cpp']}
    }
    assert max(errors)<mp.mpf('1e-16')
    assert abs(norm-exact_norm)<mp.mpf('1e-55')
    assert abs(mean-exact_mean)<mp.mpf('1e-55')
    (HERE/'verification_controls.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))

if __name__=='__main__':main()
