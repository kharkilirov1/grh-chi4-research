"""Exact finite-field identity checks for (3) and integer checks for the congruence count."""
from math import gcd, isqrt
from itertools import product

mod = 2013265921
generator = 31
for factor in (2, 3, 5):
    assert pow(generator, (mod-1)//factor, mod) != 1
assert pow(generator, mod-1, mod)==1


def root(order, index):
    assert (mod-1) % order == 0
    return pow(generator, (mod-1)//order * (index%order), mod)


def isprime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def weights(n,kind):
    if kind=="primes":
        return (1 if n%4==1 else -1) if isprime(n) and n%2 else 0
    if kind=="intervals":
        return (1 if n%4==1 else -1) if n%2 and n%7 in (0,1,2,3) else 0
    if kind=="complex-test":
        return (-1 if (n*n+n//3)%5<2 else 1)
    raise ValueError(kind)


def direct(x,q,l,values):
    total=0
    for a in range(q):
        left=right=0
        for n,c in values:
            signed=c**l
            left += signed*root(q,l*a*n*n)*root(8*x,-l*n*n)
            right += signed*root(q,-l*a*n*n)*root(8*x,l*n*n)
        total += (left%mod)*(right%mod)
    return total%mod


def pairs(x,q,l,values,control):
    qtest=q if control=="no-gcd" else q//gcd(q,l)
    total=0
    for n,c in values:
        for n2,c2 in values:
            diff=n*n-n2*n2
            residue=n-n2 if control=="linear" else diff
            if residue%qtest==0:
                total += q*(c*c2)**l*root(8*x,-l*diff)
    return total%mod


def check():
    checks=bad_gcd=bad_linear=congruences=0
    for x,q,l,kind in product((32,40,48,60),(3,4,5,6,8,10,12,15,16,24),(1,2),
                              ("primes","intervals","complex-test")):
        values=[(n,weights(n,kind)) for n in range(x+1,x+32)]
        values=[(n,c) for n,c in values if c]
        ref=direct(x,q,l,values)
        assert ref==pairs(x,q,l,values,"correct")
        bad_gcd+=ref!=pairs(x,q,l,values,"no-gcd")
        bad_linear+=ref!=pairs(x,q,l,values,"linear")
        checks+=1
        for d in range(1,32):
            qp=q//gcd(q,l)
            count=sum((d*(2*n+d))%qp==0 for n in range(x+1,x+32))
            assert count*qp<=2*(qp+31*gcd(qp,d))
            congruences+=1
    assert bad_gcd and bad_linear
    print(f"exact finite-field identities: {checks}; congruence counts: {congruences}")
    print(f"detected controls: ignored gcd {bad_gcd}; linear residue substituted {bad_linear}")


if __name__=="__main__":
    check()
