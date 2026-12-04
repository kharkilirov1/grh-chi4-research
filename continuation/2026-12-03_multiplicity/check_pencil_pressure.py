"""Independent finite checks of order rank and the signed scale identity."""
from fractions import Fraction as F
from math import comb, factorial, prod


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def convolution(a,b,N):
    z=[0]*(N+1)
    for i in range(1,N+1):
        if a[i]:
            for j in range(1,N//i+1):
                z[i*j]+=a[i]*b[j]
    return z


def det(a):
    a=[list(map(F,row)) for row in a]; out=F(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return 0
        if j!=i:a[i],a[j]=a[j],a[i];out=-out
        pivot=a[i][i];out*=pivot
        for j in range(i+1,len(a)):
            coeff=a[j][i]/pivot
            for l in range(i,len(a)):a[j][l]-=coeff*a[i][l]
    return out


def pencil():
    tests=0
    for D in (1,2,3):
        lim=3**D; m=D+1
        inv=[0]*(lim+1);inv[1]=1
        # Dirichlet recursion with the forward chi, not the binomial answer.
        for n in range(2,lim+1):
            inv[n]=-sum(chi(j)*inv[n//j] for j in range(2,n+1) if n%j==0)
        unit=[0]*(lim+1);unit[1]=1
        for r in (1,3):
            z=unit;seq=[]
            for j in range(r+2*m+3):
                seq.append(sum(F(z[n],n*n) for n in range(1,lim+1)))
                z=convolution(z,inv,lim)
            for u in (F(2,5),F(-4,9),F(3,2)):
                raw=[1-u**j*v for j,v in enumerate(seq)]
                hank=lambda x,size:det([[x[r+i+j] for j in range(size)] for i in range(size)])
                N=m*(r+D)
                goal=(-1)**(m+D*(D+1)//2)*F(1,lim**2)**m*u**N*(1-u)**(2*m)
                assert goal!=0 and hank(raw,m+1)==goal and hank(raw,m+2)==0
                assert hank(raw,m+1)!=goal/(1-u)**m
                tests+=1
    return tests


def pressure():
    # Independent physical integration of a sharp step vs its vertical
    # Poisson Gram for one/two true odd primes; rational weights n^(-1)
    # rather than n^(-1/2) solely to avoid approximating radicals.
    for k in (1,3,7,11):
        terms=sorted((3**i*5**j,F(comb(k,i)*(-1)**j*comb(k,j),3**i*5**j))
                     for i in range(k+1) for j in range(k+1))
        for u in (1,2):
            def direct(unsigned):
                step=0; total=0
                for j,(n,a) in enumerate(terms):
                    step+=abs(a) if unsigned else a
                    dr=F(1,n**(2*u))-(F(1,terms[j+1][0]**(2*u)) if j+1<len(terms) else 0)
                    total+=dr*step**2
                return total
            freq=sum(a*b*F(1,(m*n)**u)*F(min(n,m),max(n,m))**u
                     for n,a in terms for m,b in terms)
            assert freq==direct(False) and freq<direct(True)
    # The disk coordinate in the dual relation is q, not its inverse.
    b=F(2,9);u=F(3,5);q=(u-b)/(u+b)
    assert 0<q<1 and b+2*b*q/(1-q)==u and (1+q)/(1-q)==u/b
    return 8


def jets():
    x=F(2,5); b=F(1,3)
    def lag(j,t):
        return sum(comb(j,l)*(-t)**l/factorial(l) for l in range(j+1))
    def cell(k,j,d):
        # True moment of the kth convolution of this finite tilted profile.
        return sum(comb(k,l)*x**l*(1-x)**(k-l)*lag(j,2*b*(l-d)) for l in range(k+1))
    for steps in ([4,5,6,7],[4,6,8,10],[4,5,12,15],[4,5,5,7]):
        target=(-2*b*x)**6*prod(v-u for j,u in enumerate(steps) for v in steps[j+1:])/12
        for d in (30,800):
            assert det([[cell(k,j,d) for j in range(4)] for k in steps])==target
    return 8


if __name__=='__main__':
    assert __debug__
    print(f'PASS {pencil()} rational order pencils: exact maximal minor and next zero; '
          'dropped confluent factor rejected.')
    print(f'PASS {pressure()} signed integrals of sharp heads equal the scale-frequency '
          'Gram over exact rationals; replacing signs before squaring changes every test.')
    print(f'PASS {jets()} tilted-profile determinants, including repeated order with zero volume; '
          'changing physical threshold 30 to 800 preserves the dephased volume.')
