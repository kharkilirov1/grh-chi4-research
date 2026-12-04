"""Finite exact checks of transport, full rows, true masks and the signed flow."""
from fractions import Fraction as Q
from functools import cache
from math import prod, factorial
from itertools import combinations


P=(3,5,7,11,13,17,19)  # opposite pairs (5,3),(13,11); nonempty residual core
A={3,5,11,13}
allq=[prod(s) for n in range(len(P)+1) for s in combinations(P,n)]
def chi(p): return (0,1,0,-1)[p%4]
def ps(q): return [p for p in P if q%p==0]
def M(q): return prod(-chi(p) for p in ps(q))
def C(ss): return prod((1-Q(1,p**3) for p in ss),start=Q(1))
def V(q,y):
    x=y/q
    return M(q)*q*x**4/(1+x)**8  # rational test profile; no spectral assertion
@cache
def G(q,y):
    return C(p for p in P if q%p)*sum((Q(b,q)**3*V(b,y) for b in allq if q%b==0),Q(0))
def core(q): return prod(p for p in ps(q) if p not in A)
@cache
def B(e,y): return sum(G(q,y) for q in allq if core(q)==e)


def main():
    for b in allq:
        assert sum(C(p for p in P if q%p)*Q(b,q)**3 for q in allq if q%b==0)==1
    n=bad=0
    for q in allq:
        y=Q(91)
        for p in P:
            if q%p==0: continue
            rhs=-chi(p)*p*G(q,y/p)+G(q,y)/p**3
            assert (1-Q(1,p**3))*G(q*p,y)==rhs
            bad+=rhs != -chi(p)*p*G(q,y/p)
            n+=1
    kernels=sorted(set(map(core,allq)))
    for y in map(Q,(13,91,283)):
        for e in kernels:
            ds=[d for d in allq if e%d==0]
            rhs=M(e)*e/C(ps(e))*sum(Q(M(d),d**4)*B(1,y*d/e) for d in ds)
            assert B(e,y)==rhs
        from_core=sum(M(b)*b*B(1,y/b) for b in kernels)/C(set(P)-A)
        assert from_core==sum(G(q,y) for q in allq)
    assert bad==n
    print("stochastic columns:",len(allq),"; signed real-scale transports:",n,"; deleting p^-3 term fails in",bad)
    print("uniform-core identity R2:",3*len(kernels),"; R4 full signed reconstructions: 3")
    # Polynomial in a formal amplitude parameter x.  Nodes are primes and all
    # logs, incl. the odd higher powers, have independent finite coefficient tests.
    N=18; z=2
    # Each cell contains a surplus, the chosen node is its first prime.
    cells=[(3,5,7),(11,13,17),(19,)]
    xs={p:Q(1,p**z) for p in P}
    signed=[Q(1)]+[Q(0)]*N
    for p in P:
        for j in range(N,0,-1):signed[j]-=chi(p)*xs[p]*signed[j-1]
    even=[Q(0)]*(N+1);corr=even.copy();linear=even.copy()
    for c in cells:
        v=xs[c[0]]
        linear[1]-=sum(map(chi,c))*v
        for p in c:
            corr[1]-=chi(p)*(xs[p]-v)
            for j in range(2,N+1):
                if j%2: corr[j]-=chi(p)*xs[p]**j/j
                else: even[j]-=xs[p]**j/j
    def exp_series(log):
        b=[Q(1)]
        for j in range(1,N+1): b.append(sum(k*log[k]*b[j-k] for k in range(1,j+1))/j)
        return b
    assert exp_series([a+b+c for a,b,c in zip(even,corr,linear)])==signed
    wrong=exp_series([b+c for b,c in zip(corr,linear)])
    assert wrong[:2]==signed[:2] and wrong[2]!=signed[2]
    assert exp_series([a+b-c for a,b,c in zip(even,corr,linear)])[1]!=signed[1]
    print("F2 coefficient identities through degree",N,"; omitted double branch first differs at 2, sign of generator at 1")
    # Exp(-t d) groups repeated indices; each resulting node product has exactly
    # the multinomial coefficient after permutations, not a squarefree mask.
    nodes=[(c[0],sum(map(chi,c))) for c in cells]
    curr={1:Q(1)}
    for j in range(1,7):
        nxt={}
        for m,a in curr.items():
            for p,d in nodes: nxt[m*p]=nxt.get(m*p,Q(0))-a*d/j
        for m,a in nxt.items():
            v=m; expected=Q(1)
            for p,d in nodes:
                k=0
                while v%p==0:k+=1;v//=p
                expected*=Q((-d)**k,factorial(k))
            assert v==1 and a==expected
        assert sum(abs(a)/m**2 for m,a in nxt.items())==sum(Q(abs(d),p**2) for p,d in nodes)**j/factorial(j)
        curr=nxt
    print("F4: 6 exact multinomial depths and 6 exact weighted l1 norms; depth-two repeated nodes nonzero")


if __name__=="__main__":
    main()
