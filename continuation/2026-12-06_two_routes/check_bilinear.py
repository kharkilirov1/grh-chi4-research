"""Exact regression tests for the bilinear estimate and selected prime populations."""
from fractions import Fraction
from math import isqrt
from collections import Counter


def test_bilinear_differences():
    # Arrays count coefficients modulo z^q-1, so all evaluations at q-th roots work.
    tests = 0
    for q in (2, 3, 4, 7, 12, 19):
        for start, width in ((50,27), (80,44), (60,60)):
            direct, by_pair = [0]*q, [0]*q
            for v in range(7, 22):
                fiber = [0]*q
                for u in range(4, 13):
                    if start < u*v <= start+width:
                        fiber[(u*v)**2 % q] += (u % 3)-1
                for i,a in enumerate(fiber):
                    for j,b in enumerate(fiber):
                        direct[(i-j) % q] += a*b
            for u in range(4,13):
                for r in range(4,13):
                    vs = [v for v in range(7,22) if
                          start < u*v <= start+width and start < r*v <= start+width]
                    d = u*u-r*r
                    for v in vs:
                        by_pair[d*v*v % q] += (u%3-1)*(r%3-1)
                    # Weyl differencing on this intersection, including both signs of the shift.
                    lhs = Counter(d*(v*v-w*w)%q for v in vs for w in vs)
                    rhs = Counter()
                    if vs:
                        rhs[0] = len(vs)
                        for shift in range(1,len(vs)):
                            for w in range(vs[0],vs[-1]-shift+1):
                                s = d*(2*w*shift+shift*shift)
                                rhs[s%q] += 1
                                rhs[-s%q] += 1
                    assert lhs == rhs
            assert direct == by_pair
            tests += 1
    return tests


def test_exponents():
    for j in range(1,500):
        b = Fraction(j,1000)
        h = 1-b/2
        g = min((h-Fraction(1,2))/4, (h-Fraction(2,3))/2)
        assert g > Fraction(1,24)
        assert Fraction(2,3)-h <= -2*g
        assert h-Fraction(1,2) >= 4*g
        assert 2*h-Fraction(2,3) >= 4*g
        assert 1-h/2+2*g <= h-g
        assert 3*h-1-4*g > 4*g
        assert h-g > Fraction(1,2)+b/4
        assert 2*(h-g-b/4) == 2-3*b/2-2*g


def test_real_primes():
    # b=1/3 makes R=10^6 and H=10^5 exact integers.
    lo, hi = 10**6, 11*10**5
    flags = bytearray([1])*(hi+1)
    flags[0:2] = b'\0\0'
    for p in range(2,isqrt(hi)+1):
        if flags[p]:
            n = (hi-p*p)//p+1
            flags[p*p:hi+1:p] = bytes(n)
    primes = [p for p in range(lo+1,hi+1) if flags[p]]
    cho = lambda p: 1 if p%4==1 else -1
    for module, selection in [(8,{1,3}), (12,{1,7})]:
        block = [p for p in primes if p%module in selection]
        # After removing the common unit factor e(1/16), the value at theta=1/16 is real integral.
        at0 = sum(cho(p) for p in block)
        at16 = sum(cho(p)*(1 if p*p%16==1 else -1) for p in block)
        if module==8:
            assert at16 == len(block)
        print(f"Actual primes ({lo}, {hi}]: mod {module} {sorted(selection)}:",
              f"N={len(block)}, Theta(0)={at0}, e(-1/16)*Theta(1/16)={at16}")
    print(f"Full interval: {len(primes)} primes")


if __name__ == "__main__":
    count = test_bilinear_differences()
    test_exponents()
    test_real_primes()
    print(f"PASS: {count} exact bilinear group-ring identities, Weyl shifts, 499 exponents.")
