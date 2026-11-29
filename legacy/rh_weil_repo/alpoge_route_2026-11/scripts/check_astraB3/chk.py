from mpmath import mp, mpf, log, loggamma
from sympy import primerange, factorint
mp.dps=40
C=mpf('-0.2456095847773141723888')
chi=lambda n:[0,1,0,-1][n%4]
def K(n,x): return max(mpf(0),mpf(1)/n-mpf(1)/x)
def sums(x):
    S=A=mpf(0)
    for p in primerange(3,x+1):
        q=p
        while q<=x:
            S+=log(p)*chi(q)*K(q,x); A+=log(p)*K(q,x); q*=p
    return S,A
for x in (16,64,256,1024):
    m=int(mp.sqrt(x)); S,A=sums(x)
    # identity (3): sum over inert p of 2 log p * sum_{j odd}K
    lhs=mpf(0)
    for p in primerange(3,x+1):
        if chi(p)==-1:
            wp=(p+1)*sum(K(p**j,x) for j in range(1,60,2))
            lhs+=wp*(2*log(p)/(p+1))
    lf=loggamma(x+1); v2=sum(x//2**k for k in range(1,20))
    hfact=m*((lf-v2*log(2))/x - C)
    print(x,m,mp.nstr(S,8),mp.nstr(m*(A-S),7),mp.nstr(hfact,7),"id3 err",mp.nstr(abs(lhs-(A-S)),3),
          " h*=",mp.nstr(m*(A-C),6)," m*r=",mp.nstr(m*(S-C),5))
# class group orders and inertia exponents
def h(F):
    from fractions import Fraction
    r=Fraction(F)
    for p in factorint(F): r*=Fraction(p-chi(p),p)
    return r/2
print("|G_15|,|G_105|,|G_195| =",h(15),h(105),h(195))
for p in (7,13): print(p,"1/e_p=",f"1/{p-chi(p)}"," coef(2)=",f"{1-chi(p)}/{p-chi(p)}")
