"""Certified signed energy for the complete prime window R=65536, b=1/16.

Python 3 + NumPy. All calculations used for the certificate are integer or
rational. The fixed-point FFT is implemented here, not delegated to an
unvalidated floating-point FFT. The bit-reversed order of the answers is immaterial.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import numpy as np


def primes_between(R, H):
    sieve = bytearray([1])*(R+H+1)
    sieve[0:2] = b'\x00\x00'
    for p in range(2, isqrt(R+H)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((R+H-p*p)//p+1)
    return np.array([p for p in range(R+1, R+H+1) if sieve[p]], dtype=np.int64)


def group_correlations(primes, groups):
    freq=(primes*primes-primes[0]*primes[0])//24
    assert np.all((primes*primes-primes[0]*primes[0])%24==0)
    width=int(freq[-1])//groups+1
    sign=2*(primes%4==1).astype(np.int64)-1
    corr=np.zeros(width, dtype=np.int64)
    corr[0]=len(primes)
    for k in range(groups):
        use=freq//width==k
        items=freq[use]
        weights=sign[use]
        for i in range(len(items)-1):
            # The indices updated in one row are distinct.
            corr[items[i+1:]-items[i]]+=weights[i]*weights[i+1:]
    return corr,int(freq[-1])


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def atan_partial(q):
    # Alternating, 25 terms. Machin: pi=16 atan(1/5)-4 atan(1/239).
    return sum(F((-1)**n,(2*n+1)*q**(2*n+1)) for n in range(25))


def root_table(J,S):
    k=J.bit_length()-1
    pi_approx=16*atan_partial(5)-4*atan_partial(239)
    pi_err=F(16,51*5**51)+F(4,51*239**51)
    assert 3<pi_approx<4 and pi_err < F(1,10**30)
    # Compact rational pi to keep numerator lengths small in the Taylor series.
    denom=10**22
    pi_short=F(near(pi_approx*denom),denom)
    assert abs(pi_short-pi_approx)+pi_err < F(1,denom)
    x=np.empty(J//2,dtype=np.int64); y=np.empty_like(x)
    x[0]=S;y[0]=0
    for j in range(k-1):
        n=1<<j
        t=2*pi_short*n/J
        assert 0<=t<2
        # Degree 27 Taylor polynomial of exp(it), componentwise.
        re=sum((-1)**v*t**(2*v)/factorial(2*v) for v in range(14))
        im=sum((-1)**v*t**(2*v+1)/factorial(2*v+1) for v in range(14))
        assert F(2**28,factorial(28))+F(1,denom) < F(1,4*S)
        u=near(S*re);v=near(S*im)
        assert abs(u)<=S+1 and abs(v)<=S+1
        # The rounded root has complex error <=2/S.
        x[n:2*n]=(x[:n]*u-y[:n]*v+S//2)//S
        y[n:2*n]=(x[:n]*v+y[:n]*u+S//2)//S
    return x,y


def ceil_div(a,b):
    return -(-a//b)


def certified_grid(corr,J):
    k=J.bit_length()-1
    S=1<<27
    T=1<<15
    assert J==1<<k and len(corr)<J//2
    mass=int(abs(corr[0])+2*np.abs(corr[1:]).sum())
    delta=F(4*k,S)
    # Each root-table entry uses at most k rounded complex multiplications.
    assert ((1+F(2,S))**k-1)*F(3,2)<=delta
    # Every exact output has a unique path from each participating input.
    # First term bounds all distorted input weights, second all roundings.
    err=mass*((1+delta)**k-1)+((2+delta)**k-1)/(T*(1+delta))
    error=ceil_div(err.numerator,err.denominator)
    # A butterfly forms one difference; two products form each coordinate.
    assert 4*(mass+error+1)*T*(S+S*delta+2)+S < 2**63-1
    assert 2*(S+S*delta+2)**2+S < 2**63-1
    x,y=root_table(J,S)
    real=np.zeros(J,dtype=np.int64);imag=np.zeros_like(real)
    d=len(corr)-1
    real[:d+1]=corr*T
    real[-d:]=corr[1:][::-1]*T
    for stage in range(k,0,-1):
        length=1<<stage;half=length//2
        re=real.reshape(-1,length);im=imag.reshape(-1,length)
        dr=re[:,:half]-re[:,half:]; di=im[:,:half]-im[:,half:]
        re[:,:half]+=re[:,half:]; im[:,:half]+=im[:,half:]
        tr=x[::J//length]; ti=y[::J//length]
        re[:,half:]=(dr*tr-di*ti+S//2)//S
        im[:,half:]=(dr*ti+di*tr+S//2)//S
    return ceil_div(int(real.max()),T),error,mass


def window_right(r):
    """Floor of r+r^(31/32) at an integer r."""
    lo=0
    hi=r+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**32<=r**31:
            lo=mid
        else:
            hi=mid
    return r+lo


def check_ranges(R,H,B,N):
    center_end=R+H
    assert window_right(R)==center_end
    for half_width in (256,512,1024,1536):
        low=R-half_width
        high=R+half_width
        end_low=window_right(low)
        end_high=window_right(high)
        def count(a,b):
            return len(primes_between(a,b-a))
        lower_left=count(low,R)
        lower_right=count(end_low,center_end)
        upper_left=count(R,high)
        upper_right=count(center_end,end_high)
        Bmax=B+max(lower_left+lower_right,upper_left+upper_right)
        n_min=N-max(lower_right,upper_left)
        n_max=N+max(lower_left,upper_right)
        span=(end_high**2-low**2)//24
        print("continuous half_width, Bmax, N range =", half_width, Bmax, n_min, n_max)
        for m in (12,14,16,18,20,22):
            t=F(n_max*m*m,2*Bmax*(Bmax-m))
            assert t<16
            amp=F(Bmax**m,factorial(m))*(1-t/16)**(-16)
            inv_signed=low**m/amp**2
            unsigned=F(comb(n_min,m)**2,(m*span+1)*high**m)
            if inv_signed>1 and unsigned>1:
                print(f"  m={m}: signed/X <= 1/{inv_signed.numerator//inv_signed.denominator}; unsigned/X >= {unsigned.numerator//unsigned.denominator}")


def main():
    R=65536
    H=isqrt(2**31)    # floor(R^(31/32)), so b=1/16.
    G=64;J=1<<24
    primes=primes_between(R,H)
    corr,span=group_correlations(primes,G); N=len(primes)
    peak,err,mass=certified_grid(corr,J)
    # At a maximum F'=0. Taylor costs <= pi^2/J^2 sum h^2 |c_h|.
    # Use Python integers for the weighted sum; avoid int64 accumulation.
    curvature=ceil_div(10*sum(h*h*abs(int(c)) for h,c in enumerate(corr)),J*J)
    # Bernstein on F - max(F)/2, twice; F is nonnegative.
    n=len(corr)-1
    divisor=4*J*J-10*n*n
    assert divisor>0
    second_bound=ceil_div((peak+err)*4*J*J,divisor)
    Fmax=min(peak+err+curvature,second_bound)
    B=isqrt(G*Fmax)
    if B*B<G*Fmax:B+=1
    print("R H N =",R,H,N,"compressed span =",span)
    print("groups J mass grid rounding curvature =",G,J,mass,peak,err,curvature)
    print("Fmax signed-amplitude upper =",Fmax,B)
    for m in (12,14,16,18,20,22):
        # exp(x) <= (1-x/16)^(-16) for 0 <= x < 16.
        t=F(N*m*m,2*B*(B-m))
        assert B>m and t<16
        V=F(B**m,factorial(m))*(1-t/16)**(-16)
        signed_ratio=V**2/R**m
        unsigned_ratio=F(comb(N,m)**2,(m*span+1)*R**m)
        print(f"m={m:2d}: unsigned/X >= {unsigned_ratio.numerator//unsigned_ratio.denominator},"
              f" signed/X <= 1/{signed_ratio.denominator//signed_ratio.numerator}"
              if signed_ratio<1 else f"m={m:2d}: signed certificate exceeds threshold")
        if m==16:
            assert unsigned_ratio>100 and signed_ratio<1
    check_ranges(R,H,B,N)
    print("Exact integer and rational certificate passed.")


if __name__=='__main__':
    main()
