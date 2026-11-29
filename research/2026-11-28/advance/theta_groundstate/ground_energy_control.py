"""Numerical control, not an interval certificate.

Prediction recorded before the computation:
1. The theta-kernel derivative is a global radical vector, so the transformed
   archimedean energy plus positive-prime energies minus inert-prime energies
   must cancel to quadrature precision.
2. The p=3 negative energy is expected already to exceed the archimedean
   energy. This is an exploratory stronger obstruction; only the total-inert
   obstruction is established analytically before running this script.
3. N=128,192,256 Gauss-Legendre resolutions should agree in stable digits.

All variables are additive u. K=2 exp(3u/2) eta(i exp(2u))^3.
The test is h=K'/K, so f=K'. Parity is used to evaluate eta only at x>=1.
"""
import json
import math
import numpy as np
from scipy.special import roots_legendre


def logk_and_score(u):
    z = np.abs(np.asarray(u, dtype=float))
    x = np.exp(2*z)
    logk = math.log(2) + 1.5*z - math.pi*x/4
    score = 1.5 - math.pi*x/2
    correction = np.zeros_like(x)
    for m in range(1, 13):
        q = np.exp(-2*math.pi*m*x)
        logk += 3*np.log1p(-q)
        correction += m*q/(1-q)
    score += 12*math.pi*x*correction
    return logk, np.sign(u)*score


def quadrature(n):
    nodes, weights = roots_legendre(n)
    x, wx = 2*(nodes+1), 2*weights  # center coordinate x in [0,4]

    def energy(v):
        v = np.atleast_1d(v)
        lp, hp = logk_and_score(x[None,:]+v[:,None]/2)
        lm, hm = logk_and_score(x[None,:]-v[:,None]/2)
        return 2*(np.exp(lp+lm)*(hp-hm)**2) @ wx

    v, wv = 2.25*(nodes+1), 2.25*weights  # positive jumps v in [0,4.5]
    arch = float(np.dot(wv, np.exp(-v/2)/np.sinh(v)*energy(v))/2)
    primes = [p for p in range(3,100,2) if all(p%d for d in range(2,math.isqrt(p)+1))]
    entries=[]
    for p in primes:
        power, exponent = p, 1
        while power < 100:
            sign = (1 if p%4==1 else -1)**exponent
            ev=float(energy(math.log(power))[0])
            weighted=math.log(p)/math.sqrt(power)*ev
            entries.append({'n':power,'sign':sign,'jump_energy':ev,'weighted_energy':weighted})
            power*=p; exponent+=1
    entries.sort(key=lambda row:row['n'])
    positive=sum(row['weighted_energy'] for row in entries if row['sign']>0)
    negative=sum(row['weighted_energy'] for row in entries if row['sign']<0)
    e3=next(row['weighted_energy'] for row in entries if row['n']==3)
    e5=next(row['weighted_energy'] for row in entries if row['n']==5)
    lk, hk=logk_and_score(x)
    return {
        'N':n,'arch':arch,'positive_prime_energy_n_lt_100':positive,
        'negative_prime_energy_n_lt_100':negative,
        'signed_total':arch+positive-negative,
        'p3_weighted_energy':e3,'p5_weighted_energy':e5,
        'p3_minus_arch':e3-arch,'p3_over_arch':e3/arch,
        'Kprime_norm2':float(2*np.dot(wx,np.exp(2*lk)*hk*hk)),
        'entries':entries[:12],
    }


if __name__=='__main__':
    for n in (128,192,256):
        print(json.dumps(quadrature(n)),flush=True)
