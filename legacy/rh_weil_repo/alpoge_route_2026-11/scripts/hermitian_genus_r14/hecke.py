import itertools, math
from fractions import Fraction as F
import numpy as np
from sympy import Matrix
# K = Q(w), w^2 = w - 2. element (a,b)=a+bw
def mul(x,y): return (x[0]*y[0]-2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def conj(x): return (x[0]+x[1], -x[1])
Z0=(0,0);ONE=(1,0);W=(0,1)
def h(G,x,y):
    s=Z0
    for i in range(3):
        for j in range(3):
            s=add(s,mul(mul(x[i],G[i][j]),conj(y[j])))
    return s
GI=[[ONE,Z0,Z0],[Z0,ONE,Z0],[Z0,Z0,ONE]]
GK=[[(2,0),(-1,0),(-1,0)],[(-1,0),(2,0),W],[(-1,0),conj(W),(2,0)]]
def vec(z): return [(z[0],z[1]),(z[2],z[3]),(z[4],z[5])]
def flat(v): return [c for e in v for c in e]
E6=[[1 if i==j else 0 for j in range(6)] for i in range(6)]
def qmat(G):  # bilinear B with h(y,y)=y^T B y on Q^6 (O-coordinates)
    B=[[F(0)]*6 for _ in range(6)]
    for i in range(6):
        for j in range(6):
            s=h(G,vec(E6[i]),vec(E6[j])); t=h(G,vec(E6[j]),vec(E6[i]))
            B[i][j]=F(s[0]+t[0],2)+F(s[1]+t[1],4)  # Re(a+bw)=a+b/2 ; symmetrize
    return B
def gram(basis,Bq):
    n=len(basis)
    return [[sum(basis[a][i]*Bq[i][j]*basis[b][j] for i in range(6) for j in range(6)) for b in range(n)] for a in range(n)]
def lll(basis,Bq,delta=F(3,4)):
    b=[list(v) for v in basis]; n=len(b)
    def ip(u,v): return sum(u[i]*Bq[i][j]*v[j] for i in range(6) for j in range(6))
    k=1
    while k<n:
        # Gram-Schmidt
        bs=[];mu=[[F(0)]*n for _ in range(n)]
        for i in range(n):
            v=list(b[i])
            for j in range(i):
                mu[i][j]=ip(b[i],bs[j])/ip(bs[j],bs[j]); v=[v[t]-mu[i][j]*bs[j][t] for t in range(6)]
            bs.append(v)
        for j in range(k-1,-1,-1):
            q=round(mu[k][j])
            if q: b[k]=[b[k][t]-q*b[j][t] for t in range(6)]; return_flag=True
        bs=[];mu=[[F(0)]*n for _ in range(n)]
        for i in range(n):
            v=list(b[i])
            for j in range(i):
                mu[i][j]=ip(b[i],bs[j])/ip(bs[j],bs[j]); v=[v[t]-mu[i][j]*bs[j][t] for t in range(6)]
            bs.append(v)
        if ip(bs[k],bs[k]) >= (delta-mu[k][k-1]**2)*ip(bs[k-1],bs[k-1]): k+=1
        else: b[k],b[k-1]=b[k-1],b[k]; k=max(k-1,1)
    return b
def count_short(basis,Bq,maxn):
    b=lll(basis,Bq); Gm=np.array([[float(x) for x in r] for r in gram(b,Bq)])
    cnt={}
    R=2
    for c in itertools.product(range(-R,R+1),repeat=6):
        if not any(c): continue
        v=np.array(c); n=v@Gm@v
        if n<=maxn+1e-9:
            k=round(n); cnt[k]=cnt.get(k,0)+1
    return cnt
def zbasis(gens,den):
    # gens rational 6-vectors; return Z-basis (HNF) of their Z-span
    M=Matrix([[int(x*den) for x in g] for g in gens])
    from sympy.matrices.normalforms import hermite_normal_form
    H=hermite_normal_form(M.T).T  # rows basis
    rows=[list(H.row(i)) for i in range(H.rows) if any(H.row(i))]
    return [[F(x,den) for x in r] for r in rows]
if __name__=="__main__":
    for name,G in (("I3",GI),("Klein",GK)):
        Bq=qmat(G); print(name,"det",Matrix(gram(E6,Bq)).det(),"short",count_short(E6,Bq,2))
