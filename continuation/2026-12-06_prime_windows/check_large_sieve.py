"""Finite checks of the residue-class decomposition behind the rational arc bound."""
from collections import Counter
from cmath import exp
from math import isqrt, pi, sqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def main():
    integer_tests = 0
    fourier_tests = 0
    worst = 0.
    for R in (132, 481, 1200, 5000):
        H = round(R**.8)
        Q = max(3,isqrt(H))
        ps = [p for p in range(R+1,R+H+1) if prime(p)]
        for q in [k for k in range(Q,2*Q+1) if prime(k)]:
            for selected in (ps,[p for p in ps if p%8 in (1,3)]):
                for cut in (len(selected)//2,len(selected)):
                    inputs=selected[:cut]
                    delta=Counter()
                    for p in inputs:
                        delta[p%q]+=1 if p%4==1 else -1
                    d=sum(delta.values())
                    q1=q
                    variance_numerator=q1*sum(x*x for x in delta.values())-d*d
                    scaled_l1=sum(abs(q1*delta[u]-d) for u in range(q))
                    assert scaled_l1**2<=q1**2*variance_numerator
                    integer_tests+=1
                    for j in range(1,q):
                        def phase(n):
                            return exp(2j*pi*((j*n*n)%q)/q)
                        true_sum=sum((1 if p%4==1 else -1)*phase(p) for p in inputs)
                        mean=d/q1*sum(phase(u) for u in range(q))
                        residual=sum((delta[u]-d/q1)*phase(u) for u in range(q))
                        worst=max(worst,abs(true_sum-mean-residual))
                        assert abs(mean)<=abs(d)/sqrt(q)+1.e-10
                        assert abs(residual)<=sqrt(variance_numerator)+1.e-10
                        fourier_tests+=1
    assert worst<1.e-10
    print("Exact residue-variance bounds:",integer_tests)
    print("Numerical Fourier decompositions:",fourier_tests)
    print(f"Maximum reconstruction discrepancy: {worst:.3g}")


if __name__ == '__main__':
    main()
