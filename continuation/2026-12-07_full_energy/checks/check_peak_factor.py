"""Exact checks of the rational peak classification and the sinc profile integral."""
from fractions import Fraction as F
from math import comb, factorial, gcd


def atan_bounds(q, terms):
    value=sum((F((-1)**n,(2*n+1)*q**(2*n+1)) for n in range(terms)), F(0))
    tail=F((-1)**terms,(2*terms+1)*q**(2*terms+1))
    return tuple(sorted((value,value+tail)))


def integral(m):
    # Half of the density at m for a sum of 2m independent uniforms.
    return F(sum((-1)**j*comb(2*m,j)*(m-j)**(2*m-1)
                 for j in range(m+1)), 2*factorial(2*m-1))


if __name__=="__main__":
    for q in range(1,513):
        squares={r*r%q for r in range(q) if gcd(r,q)==1}
        assert (len(squares)==1)==(24%q==0)
    print("Unique unit-square phase verified at each modulus 1..512.")
    al,au=atan_bounds(5,34)
    bl,bu=atan_bounds(239,34)
    bounds=(16*al-4*bu,16*au-4*bl)
    assert integral(1)==F(1,2) and integral(2)==F(1,3)
    for m in (16,64,256,1024):
        value=integral(m)
        lo,hi=(4*p*m*value**2/3 for p in bounds)
        a=(lo*10**8).__floor__()
        b=(hi*10**8).__ceil__()
        print(f"m={m}: square of normalized 48-peak factor lies in [{a},{b}]/10^8")
        assert 1-F(1,3*m)<lo<=hi<1
