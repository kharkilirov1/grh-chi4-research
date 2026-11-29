"""Subset of stage4/certify_continuum.py used by cert5.py (bernoulli_numbers, rat, upper_rational, digest)."""
from fractions import Fraction
import mpmath as mp

iv = mp.iv


def bernoulli_numbers(n):
    out = [Fraction(1)]
    from math import comb
    for m in range(1,n+1):
        out.append(-sum(Fraction(comb(m+1,k))*out[k] for k in range(m))/Fraction(m+1))
    return out


def rat(x):
    return iv.mpf(x.numerator)/x.denominator


def dyadic_ceil(v, scale):
    sign, mantissa, exponent, _ = v
    n = (-mantissa if sign else mantissa)*scale
    return n*(1 << exponent) if exponent >= 0 else -((-n)//(1 << -exponent))


def upper_rational(x, digits):
    H=10**digits
    return Fraction(dyadic_ceil(x._mpi_[1],H),H)


def digest(x, terms, shift, Bs):
    """psi and psi' from Euler--Maclaurin, with explicit absolute remainders."""
    w=x+shift
    psi=iv.ln(w)-1/(2*w)
    trig=1/w+1/(2*w*w)
    for k in range(1,terms+1):
        b=rat(Bs[2*k])
        psi -= b/(2*k*w**(2*k))
        trig += b/w**(2*k+1)
    b=abs(rat(Bs[2*terms]))
    e0=b/(2*terms*w.real**(2*terms))
    e1=b/w.real**(2*terms+1)
    for j in range(shift):
        psi -= 1/(x+j)
        trig += 1/(x+j)**2
    psi += iv.mpc(iv.mpf([-1,1])*e0,iv.mpf([-1,1])*e0)
    trig += iv.mpc(iv.mpf([-1,1])*e1,iv.mpf([-1,1])*e1)
    return psi,trig
