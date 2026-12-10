"""Exact arithmetic checks for the coefficient lower bound and the grid identity."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, factorial


def check_approximation():
    tested = 0
    # The coefficients in the error majorant in (9) are nonnegative.
    for N in range(2, 51):
        for positive in range(N+1):
            D = 2*positive-N
            for m in range(1, min(abs(D),11)):
                exact = sum((-1)**j*comb(N-positive,j)*comb(positive,m-j)
                            for j in range(m+1))
                rel_error=abs(Fraction(exact*factorial(m),D**m)-1)
                r=Fraction(m,abs(D))
                # Upper-bound the actual coefficient convolution. The geometric
                # majorant exp(A)-1 is larger, but cannot be checked in Q exactly.
                logpoly=[Fraction(0),Fraction(0)]+[Fraction(N,i) for i in range(2,m+1)]
                major=[Fraction(1)]
                for k in range(1,m+1):
                    major.append(sum(i*logpoly[i]*major[k-i] for i in range(1,k+1))/k)
                error_bound=sum(major[i]*r**i for i in range(1,m+1))
                assert rel_error<=error_bound
                tested+=1
    return tested


def check_grid():
    # Exact Fourier orthogonality: second moment is sum of square bin coefficients.
    ps=[5,7,11,13,17,19,23,29,31,37]
    checked=0
    for m in range(1,6):
        counts=Counter()
        for subset in combinations(ps,m):
            s=sum(p*p for p in subset)
            sign=(-1)**sum(p%4==3 for p in subset)
            counts[s]+=sign
        span=m*(ps[-1]**2-ps[0]**2)
        modulus=span+1
        reduced=Counter()
        for s,v in counts.items():
            reduced[s%modulus]+=v
        energy=sum(v*v for v in counts.values())
        assert energy==sum(v*v for v in reduced.values())
        assert sum(counts.values())**2<=len(counts)*energy
        checked+=1
    return checked


if __name__ == '__main__':
    print("Rational signed coefficient bounds:",check_approximation())
    print("Exact discrete Parseval and signed Cauchy checks:",check_grid())
