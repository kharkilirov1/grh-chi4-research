"""Two independent finite constructions of grouped signed clocks. Exact integers/rationals."""
from fractions import Fraction as F
from math import comb


def mul(a,b,N):
    c=[F(0)]*(N+1)
    for i in range(1,N+1):
        if a[i]:
            for j in range(1,N//i+1): c[i*j]+=a[i]*b[j]
    return c


def main():
    N=45
    unit=[0,1]+[0]*(N-1)
    measure=[0,1]+[0]*(N-1)
    chi=lambda n:(0,1,0,-1)[n%4]
    for n in range(2,N+1):
        measure[n]=-sum(measure[j]*chi(n//j) for j in range(1,n) if n%j==0)
    U=[[F(0)]*(N+1) for _ in range(N+1)]
    V=[[F(0)]*(N+1) for _ in range(N+1)]
    for n in range(1,N+1):
        walks={0:1}
        for j in range(1,N+1):
            live={}; hit=0
            for x,count in walks.items():
                for y in (x-1,x+1):
                    if abs(y)==n:hit+=count
                    else:live[y]=live.get(y,0)+count
            U[j][n]=F(hit,2**j);walks=live
            if n<=j and (j-n)%2==0:V[j][n]=F(n*comb(j,(j-n)//2),j*2**j)
    def step(table,c):return [sum(x*y for x,y in zip(row,c)) for row in table]
    def power(c,l):
        x=unit
        for _ in range(l):x=mul(x,c,N)
        return x
    outputs=[]
    for lengths in [(1,1,1),(2,1),(3,)]:
        a=b=unit
        for l in lengths:
            a=mul(a,step(U,power(measure,l)),N)
            b=mul(b,[2*t for t in step(V,power(measure,l-1))],N)
        assert a==b;outputs.append(tuple(a))
    assert len(set(outputs))==3 and all(q>=0 for q in outputs[0])
    print('3 partitions of order 3: 135 signed coefficients matched by exit DP vs ballot/inversion; '
          'all tables distinct; fully separated outputs nonnegative.')
    # Sign of actual merged order-two coefficient by binomial numerator.
    j=4001
    mu=[1]*(j+1); primes=[True]*(j+1)
    for p in range(2,j+1):
        if primes[p]:
            for r in range(p,j+1,p):
                mu[r]*=-1
                if r>p:primes[r]=False
            for r in range(p*p,j+1,p*p):mu[r]=0
    # Work in units (2/j)*Pr(S_j=1) to keep witness readable.
    C=comb(j,(j-1)//2);u=C; s=0; unsigned=0
    for n in range(1,j+1,2):
        s+=mu[n]*chi(n)*n*u;unsigned+=abs(mu[n])*n*u
        u=u*(j-n)//(j+n+2)
    assert -72*C < 10*s < -71*C and unsigned>0
    print('true order-two merged clock at j=4001: scaled output strictly in (-7.2,-7.1); '
          'both the separated clock at 4001 and the unsigned control are positive.')
    # q(y)^1 has positive coefficients at all odd indices incl 1 and 4001.
    assert comb(j,(j-1)//2)>0


if __name__=='__main__':
    assert __debug__
    main()
