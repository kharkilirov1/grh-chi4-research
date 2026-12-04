"""Exact finite witnesses for the Jordan sieve, cubic paths, and conductor grouping."""
from fractions import Fraction as F
from math import gcd, comb, prod


def div(n):
    return [k for k in range(1,n+1) if n%k==0]


def chi(n):
    return (0,1,0,-1)[n%4]


P=105
D=div(P)
mu={1:1}
for n in range(2,2*P+1):
    mu[n]=-sum(mu[d] for d in div(n)[:-1])


def jordan(n):
    return sum(mu[d]*(n//d)**2 for d in div(n))


def ram(q,n):
    return sum(d*mu[q//d] for d in D if q%d==0 and n%d==0)


def weight(q,ds):
    return sum((F(mu[d],d**3) for d in ds if d%q==0),F(0))


def sieve(n,ds):
    return sum((F(mu[d],d*d) for d in ds if n%d==0),F(0))


def paths(T,n):
    v={0:1}
    counts=[0]*(T+1)
    for t in range(1,T+1):
        nv={}
        for i,a in v.items():
            for j in (i-1,i+1):
                if abs(j)==n: counts[t]+=a
                else: nv[j]=nv.get(j,0)+a
        v=nv
    return counts


def conv(x,y,T):
    z=[0]*(T+1)
    for i,xi in enumerate(x):
        if xi:
            for j in range(1,T+1-i):
                z[i+j]+=xi*y[j]
    return z


def main():
    for n in range(1,81):
        assert jordan(n)==sum(gcd(gcd(i,j),n)==1 for i in range(n) for j in range(n))
    T=75; summed=[0]*(T+1)
    for n in range(1,T//3+1,2):
        v=paths(T,n); v=conv(conv(v,v,T),v,T)
        for j in range(T+1): summed[j]+=mu[n]*chi(n)*v[j]
    bad=0
    for j in range(1,T+1):
        rhs=0
        if j%2:
            modes=sum(chi(n)*n*jordan(n)*comb(j,(j-n)//2) for n in range(1,j+1,2))
            rhs=comb(j,(j-1)//2)-modes
            bad+=rhs!=comb(j,(j-1)//2)+modes
        assert j*summed[j]==rhs
    assert bad>0 and summed[3]==8
    print("80 primitive grid counts; 75 integer cubic first-exit identities; reversed Jordan sign rejected at",bad,"odd times")
    c=prod((1-F(1,p**3)) for p in (3,5,7)); A=lambda q:prod((1-F(1,p**3))**-1 for p in (3,5,7) if q%p==0)
    for n in range(-P,P+1):
        for Q in (5,7,18,40,105):
            ds=[d for d in D if d<=Q]
            assert sieve(n,ds)==sum(weight(q,ds)*ram(q,n) for q in D)
    time=31
    w={n:F(chi(n)*n**3*comb(time,(time-n)//2),2**(time+1)) for n in range(-time,time+1,2)}
    y0=sum(x*sieve(n,D) for n,x in w.items())
    bad=0
    for Q in (1,4,8,19,27,39,82,104):
        head=sum(weight(q,D)*sum(x*ram(q,n) for n,x in w.items()) for q in D if q<=Q)
        # l^(-3) absorbed explicitly after summing all reduced numerators.
        joined=wrong=F(0)
        for l in D:
            cm=sum(x*l for n,x in w.items() if n%l==0)
            f=c*F(mu[l],l**3)*A(l)*cm
            joined+=f*sum(A(v)/F(v**3) for v in D if gcd(l,v)==1 and l*v>Q)
            wrong+=f*sum(mu[v]*A(v)/F(v**3) for v in D if gcd(l,v)==1 and l*v>Q)
        assert y0-head==joined
        bad+=wrong!=joined
    assert bad>0
    # Cyclic variance: direct average vs the exact primitive-frequency diagonal.
    obs=[sum(x*sieve(n+4*h,D) for n,x in w.items()) for h in range(P)]
    var=sum(s*s for s in obs)/P
    diag=sum(weight(q,D)**2*sum(x*y*ram(q,n-j) for n,x in w.items() for j,y in w.items()) for q in D)
    assert var==diag and min(obs)<0<max(obs)
    p=7; condcount=0
    for b in range(p):
        hs=[h for h in range(P) if (4*h-b)%p==0]
        left=sum(obs[h] for h in hs)/len(hs)
        right=prod(1-F(1,k**3) for k in (3,5))*sum(x*(1-(F(1,p*p) if (n+b)%p==0 else 0)) for n,x in w.items())
        assert left==right; condcount+=1
    print("1055 exact sieve/frequency identities; 8 signed conductor tails; incorrect surviving mu(v) rejected at",bad,"cuts")
    print("true cyclic Parseval and",condcount,"CRT conditional means exact; opposite signs attained. P=105, T=31")


if __name__=="__main__":
    main()
