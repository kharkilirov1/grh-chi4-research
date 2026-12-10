"""Compare two orders of integration on the exact moving prime window."""
from math import exp, isqrt, log
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

NODES, WEIGHTS = roots_legendre(64)


def integrate(f, left, right):
    if right <= left:
        return 0.
    middle = (right+left)/2
    half = (right-left)/2
    return half * float(np.dot(WEIGHTS, f(middle+half*NODES)))


def check(a, scale, length):
    y = log(scale)
    alpha = .5-a
    left, right = y-1/length, y+1/length
    primes = [p for p in range(3, int(exp(right)*2)+1, 2)
              if all(p % j for j in range(2, isqrt(p)+1))]
    def kernel(v):
        return np.maximum(0, 1-(length*v)**2)**8 * length
    def sign(p):
        return 1 if p%4 == 1 else -1

    all_breaks = {left, right}
    contributions = []
    for p in primes:
        base = brentq(lambda x:x+x**(1-a)-p, p/3, p)
        begin, end = log(base), log(p)
        all_breaks.update(t for t in (begin,end) if left<t<right)
        if end>left and begin<right:
            contributions.append((p, end-begin))
    breaks = sorted(all_breaks)
    direct = 0.
    for u,v in zip(breaks,breaks[1:]):
        x = exp((u+v)/2)
        value = sum(sign(p) for p in primes if x<p<=x+x**(1-a))
        direct += value*integrate(lambda t:kernel(t-y)*np.exp(-alpha*t)*t,u,v)

    transformed = 0.
    wrong = 0.
    for p,delta in contributions:
        ell = log(p)
        lo = max(0.,(ell-right)/delta)
        hi = min(1.,(ell-left)/delta)
        def base_integrand(s):
            return np.exp(alpha*s*delta)*kernel(ell-y-s*delta)
        prefactor = sign(p)*ell*p**(-.5+a)*delta
        transformed += prefactor*integrate(lambda s:base_integrand(s)*(1-s*delta/ell),lo,hi)
        wrong += prefactor*integrate(base_integrand,lo,hi)
    error = abs(transformed-direct)
    control = abs(wrong-direct)
    assert error<1e-9 and control>1e-7
    print(f"a={a} x={scale} L={length}: absolute difference {error:.3g}; omitted log correction {control:.5g}")


if __name__ == "__main__":
    for params in [(.12,350,5),(.22,600,7),(.35,900,3),(.44,1200,11)]:
        check(*params)
