"""Rational enclosures of |Theta(-1/(8R))| / N for two equal-length phase deletions."""
from fractions import Fraction as F
from math import factorial, isqrt
import numpy as np

J=65536
S=1<<27


def nearest(v):
    return (2*v.numerator+v.denominator)//(2*v.denominator)


def atan_approx(q):
    return sum((F((-1)**n,(2*n+1)*q**(2*n+1))
                for n in range(28)),F(0))


def roots():
    pi_mid=16*atan_approx(5)-4*atan_approx(239)
    pi_err=F(16,57*5**57)+F(4,57*239**57)
    pi_small=F(nearest(10**22*pi_mid),10**22)
    assert abs(pi_small-pi_mid)+pi_err<F(1,10**22)
    x=np.zeros(J//2,dtype=np.int64)
    y=np.zeros(J//2,dtype=np.int64)
    x[0]=S
    k=J.bit_length()-1
    distortion=F(4*k,S)
    assert F(3,2)*((1+F(2,S))**k-1)<=distortion
    assert 2*(S*(1+distortion)+2)**2+S<2**63
    for level in range(k-1):
        n=1<<level
        t=2*pi_small*n/J
        assert t<2
        c=sum(((-1)**v*t**(2*v)/factorial(2*v) for v in range(14)),F(0))
        s=sum(((-1)**v*t**(2*v+1)/factorial(2*v+1) for v in range(14)),F(0))
        assert F(2**28,factorial(28))+F(1,10**22)<F(1,4*S)
        a,b=nearest(c*S),nearest(s*S)
        x[n:2*n]=(a*x[:n]-b*y[:n]+S//2)//S
        y[n:2*n]=(b*x[:n]+a*y[:n]+S//2)//S
    return x,y,distortion+F(4,J)


def primes_in(R,H):
    hi=R+H
    sieve=bytearray(b'\1')*(hi+1)
    for p in range(2,isqrt(hi)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((hi-p*p)//p+1)
    return np.array([R+1+i for i,v in enumerate(sieve[R+1:]) if v],dtype=np.int64)


def bounds(re,im,error,N):
    x,y=int(re.sum()),int(im.sum())
    d=isqrt(x*x+y*y)
    lo=max(F(0),(F(d,S)-len(re)*error)/N)
    hi=(F(d+1,S)+len(re)*error)/N
    return ((lo*100000).__floor__(),(hi*100000).__ceil__())


if __name__=="__main__":
    rx,ry,err=roots()
    for exponent in (16,24):
        R=1<<exponent
        H=1<<(exponent*7//8)
        p=primes_in(R,H)
        N=len(p)
        phase=(p-R)**2%(8*R)
        # The difference from e(-phase/(8R)) has modulus <= err.
        idx=((-2*J*phase+8*R)//(16*R))%J
        sign=1-2*(idx>=J//2).astype(np.int64)
        re=sign*rx[idx%(J//2)]
        im=sign*ry[idx%(J//2)]
        assert N*(S+200)<2**63
        cases={"full":phase>=0,"one quarter removed":phase>=2*R,
               "two opposite eighths removed":~((phase<R)|((phase>=4*R)&(phase<5*R)))}
        print("R H N =",R,H,N)
        results={}
        for label,keep in cases.items():
            lo,hi=bounds(re[keep],im[keep],err,N)
            results[label]=(lo,hi)
            print(label,"retained",int(keep.sum()),"normalized amplitude in",f"[{lo},{hi}]/100000")
        assert results["one quarter removed"][0]>results["two opposite eighths removed"][1]
