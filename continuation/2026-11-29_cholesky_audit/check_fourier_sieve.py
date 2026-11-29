"""Small independent diagnostics for the grouped Fourier identity.

No full Gram matrix and no hypothesis about zeros. Analytic bounds are proved
in FOURIER_SIEVE_REVIEW.md; these checks only catch algebra/normalization errors.
"""
import json
import math
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60
OUT = Path(__file__).resolve().parent

def mobius(n):
    result = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            result = -result
            if n % p == 0:
                return 0
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        result = -result
    return result

def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def primes(n):
    result = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            result.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        result.append(n)
    return result

def gq(X, q):
    return mp.fsum(mp.mpf(mobius(d))/d * mp.log(X/d)
                   for d in range(1, int(mp.floor(X))+1)
                   if math.gcd(d, q) == 1)

def coeff(D, n):
    return mobius(n)*chi(n)*mp.log(mp.mpf(D)/n)/mp.log(D)

amplitudes=[]
for D in [2, 5, 10, 30, 100]:
    for b in [1, 3, 5, 15]:
        if b>D or not mobius(b):
            continue
        for a in [1, 3, 5, 7, 11]:
            if math.gcd(a, 2*b)!=1:
                continue
            direct=-2/mp.pi * mp.fsum(coeff(D,b*d)*chi(a*d)/(a*d)
                                      for d in range(1,D//b+1))
            grouped=-2/mp.pi *chi(a)*chi(b)*mobius(b)/(a*mp.log(D))*gq(mp.mpf(D)/b,2*b)
            error=abs(direct-grouped)
            assert error<mp.mpf('1e-55')
            amplitudes.append({'D':D,'a':a,'b':b,'error':str(error)})

energies=[]
for D in [2,3,5,8,10]:
    active=[n for n in range(1,D+1) if mobius(n)*chi(n)]
    period=4*math.lcm(*range(1,D+1))
    cs={n:coeff(D,n) for n in active}
    # The step function is constant on each [j,j+1). Integer covariances
    # therefore give the exact period integral, apart from mp arithmetic.
    covariance={}
    for n in active:
        for m in active:
            covariance[n,m]=sum((1 if (j//n)%4 in [1,2] else -1)*
                                 (1 if (j//m)%4 in [1,2] else -1)
                                 for j in range(period))
    direct=mp.fsum(cs[n]*cs[m]*covariance[n,m]/(4*mp.mpf(period))
                   for n in active for m in active)
    grouped=mp.fsum(gq(mp.mpf(D)/b,2*b)**2 *
                     mp.fprod(1-mp.mpf(1)/p**2 for p in primes(b))
                     for b in active)/(4*mp.log(D)**2)
    error=abs(direct-grouped)
    assert error<mp.mpf('1e-54')
    energies.append({'D':D,'period':period,'E_direct':str(direct),
                     'E_grouped':str(grouped),'abs_error':str(error),
                     'claimed_upper':str(75*D/mp.log(D)**2)})

report={'precision_decimal_digits':mp.mp.dps,
        'status':'floating multiprecision diagnostics, not interval certification',
        'amplitude_tests':len(amplitudes),
        'max_amplitude_error':str(max(mp.mpf(x['error']) for x in amplitudes)),
        'energies':energies}
(OUT/'fourier_sieve_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
