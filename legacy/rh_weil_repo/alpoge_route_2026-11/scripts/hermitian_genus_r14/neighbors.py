import sys, itertools
from fractions import Fraction as F
from sympy import Matrix
from hecke import *
def red(x,r,p): return (x[0]+x[1]*r)%p
def find_pi(p,r):
    for a in range(-30,31):
        for b in range(-30,31):
            if a*a+a*b+2*b*b==p and (a+b*r)%p==0: return (a,b)
def neighbours(G,p,r):
    pi=find_pi(p,r); pib=conj(pi)
    Bq=qmat(G); res={'I3':0,'Klein':0}
    lines=[]
    for v in itertools.product(range(p),repeat=3):
        if any(v) and v[[i for i in range(3) if v[i]][0]]==1: lines.append(v)
    for v in lines:
        x0=[(v[i],0) for i in range(3)]; x=None
        for t in itertools.product(range(p),repeat=3):
            xx=[add(x0[i],mul(pi,(t[i],0))) for i in range(3)]
            if h(G,xx,xx)[0]%p==0: x=xx;break
        assert x
        phi=[red(h(G,x,vec(E6[i])),r,p) for i in range(6)]
        k=[i for i in range(6) if phi[i]][0]; inv=pow(phi[k],-1,p)
        gens=[]
        for i in range(6):
            if i==k: g=[0]*6; g[k]=p
            else: g=list(E6[i]); g[k]=(-phi[i]*inv)%p - 0; g[k]=-((phi[i]*inv)%p)
            gens.append([F(c) for c in g])
        for s in (ONE,W):
            z=[mul(mul(s,pib),xi) for xi in x]   # s*x*pibar ; divide by p
            gens.append([F(c,p) for c in flat(z)])
        bas=zbasis(gens,p)
        assert len(bas)==6
        d=Matrix(gram(bas,Bq)).det(); assert d==F(343,64), d
        c=count_short(bas,Bq,1)
        res['I3' if c.get(1,0)>0 else 'Klein']+=1
    return res
if __name__=="__main__":
    p=int(sys.argv[1])
    rs=[r for r in range(p) if (r*r-r+2)%p==0]
    for r in rs:
        for name,G in (("I3",GI),("Klein",GK)):
            print("p",p,"r",r,name,"->",neighbours(G,p,r),flush=True)
