"""Finite controls for the independent exterior-limit argument; no infinite proof."""
from pathlib import Path
import argparse
import hashlib
import json
import math

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
mp.mp.dps = 80
LOW_CUTOFFS = (10, 25, 50, 100)
CUTOFFS = (22027, 65536, 262144, 1048576, 2**32, 2**64)

def factor_log(n):
    for p in range(2, math.isqrt(n) + 1):
        if n % p == 0:
            z = n
            while z % p == 0:
                z //= p
            return mp.log(p) if z == 1 else mp.mpf(0)
    return mp.log(n) if n >= 2 else mp.mpf(0)

def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def finite_low(N):
    q = [mp.mpf(0)] + [chi(n)*factor_log(n) for n in range(1,N+1)]
    gram = mp.fsum(q[k]*q[l]/max(k,l) for k in range(1,N+1) for l in range(1,N+1))
    psi = mp.mpf(0)
    terms=[]
    for k in range(1,N):
        psi += q[k]
        terms.append(psi**2/(k*(k+1)))
    psi += q[N]
    steps = mp.fsum(terms) + psi**2/N
    residual=abs(gram-steps)
    assert residual < mp.mpf('1e-65')
    assert gram >= 0
    return {'N':N,'gram':mp.nstr(gram,75),'step_integral_with_endpoint':mp.nstr(steps,75),
            'absolute_residual':mp.nstr(residual,15)}

def mangoldt_sieve(nmax):
    prime=np.ones(nmax+1,dtype=bool)
    prime[:2]=False
    for p in range(2,math.isqrt(nmax)+1):
        if prime[p]:prime[p*p::p]=False
    lam=np.zeros(nmax+1,dtype=np.float64)
    for p0 in np.flatnonzero(prime):
        p=int(p0);power=p
        while power <= nmax:
            lam[power]=math.log(p)
            power*=p
    n=np.arange(nmax+1)
    chars=np.where(n%4==1,1,np.where(n%4==3,-1,0))
    return np.cumsum(lam*chars,dtype=np.float64)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=HERE/'exterior_limit_checks.json')
    args=parser.parse_args()
    ns=[math.floor(math.log(D)**2*math.log(math.log(D))) for D in CUTOFFS]
    psi=mangoldt_sieve(max(ns))
    records=[]
    for D,N in zip(CUTOFFS,ns):
        T=math.log(D);L=math.log(T);delta=math.sqrt(L)/T**2
        k=np.arange(1,N,dtype=np.float64)
        low_unscaled=float(np.sum(psi[1:N]**2/(k*(k+1)),dtype=np.float64)+psi[N]**2/N)
        low=low_unscaled/T**2
        high=8*math.log(N)/(N*T**2)*(delta**-2+math.pi**2/96)
        remainder=24/(D*T**2)*(delta**-2+math.pi**2/96)
        G_near_zero_upper=math.pi**2*delta/4
        difference_upper=math.sqrt(low)+math.sqrt(high)+math.sqrt(remainder)
        exterior_deviation_upper=2*difference_upper+difference_upper**2+G_near_zero_upper
        assert 3<=N<D and 0<=low_unscaled<=18*N
        assert all(math.isfinite(v) and v>=0 for v in (low,high,remainder,difference_upper,exterior_deviation_upper))
        records.append({'D':str(D),'T':T,'N':N,'delta':delta,
          'low_energy_before_T_squared':low_unscaled,'low_squared_norm':low,
          'high_squared_norm_majorant':high,'remainder_squared_norm_majorant':remainder,
          'G_deleted_interval_majorant':G_near_zero_upper,
          'g_minus_G_norm_majorant':difference_upper,
          'exterior_energy_minus_one_absolute_majorant':exterior_deviation_upper})
    output={'status':'PASSED_FINITE_CONTROLS','precision_decimal_digits':80,'low_identity_tolerance':'1e-65',
      'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      'expectations_sha256':hashlib.sha256((HERE/'EXPECTATIONS.md').read_bytes()).hexdigest(),
      'infinite_exterior_limit_machine_proved':False,'unknown_inner_energy_bounded':False,
      'classical_prime_counting_constant_numerically_certified':False,
      'cutoff_table_is_exterior_energy_measurement':False,
      'low_frequency_identities':[finite_low(N) for N in LOW_CUTOFFS],
      'cutoff_majorants':records}
    args.output.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':output['status'],'low_identity_cases':len(LOW_CUTOFFS),
      'cutoff_majorant_cases':len(records),'output':str(args.output)}))

if __name__=='__main__':main()
