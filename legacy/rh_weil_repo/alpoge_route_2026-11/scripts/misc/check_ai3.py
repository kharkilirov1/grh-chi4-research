import numpy as np
from sympy import primerange, factorint
# Discrete model of the shift algebra: l^2(1..c), S_n e_m = e_{nm} (nm<=c). Commutative, nilpotent, S_n=0 for n>c  (<-> T=log c).
def S(n,N):
    M=np.zeros((N,N))
    for m in range(1,N+1):
        if n*m<=N: M[n*m-1,m-1]=1
    return M
def chi4(n): return 0 if n%2==0 else (1 if n%4==1 else -1)
def run(c, coef):  # coef(p) = chi(p): completely multiplicative linear factors
    N=c; I=np.eye(N); ps=[p for p in primerange(3,c+1)]
    X={p:coef(p)*p**-0.5*S(p,N) for p in ps}
    B=I.copy()
    for p in ps: B=B@(I-X[p])
    Bh={}
    for p in ps:
        M=I.copy()
        for q in ps:
            if q!=p: M=M@(I-X[q])
        Bh[p]=M
    Bp=sum(np.log(p)*X[p]@Bh[p] for p in ps)          # d/dsigma B
    rng=np.random.default_rng(0); R=rng.normal(size=(N,N)); A=R@R.T  # arbitrary symmetric A
    lhs=B.T@A@B-(Bp.T@B+B.T@Bp)
    rhs=B.T@A@B
    for p in ps:
        G=Bh[p].T@Bh[p]; Sp=S(p,N)
        rhs=rhs-coef(p)*np.log(p)/np.sqrt(p)*(Sp.T@G+G@Sp)+2*np.log(p)/p*Sp.T@G@Sp
    # P = B^{-1}B' should equal sum Lambda(n) chi(n) n^{-1/2} S_n
    P=np.linalg.solve(B,Bp)
    P2=np.zeros((N,N))
    for n in range(2,N+1):
        f=factorint(n)
        if len(f)==1:
            p,k=list(f.items())[0]
            if p>2: P2+=np.log(p)*coef(p)**k*n**-0.5*S(n,N)
    # completed square: G-terms = sum (log p/p) Y^T G Y - 1/2 sum log p G
    sq=B.T@A@B
    for p in ps:
        G=Bh[p].T@Bh[p]; Y=np.sqrt(2)*S(p,N)-coef(p)*np.sqrt(p/2)*I
        sq=sq+np.log(p)/p*Y.T@G@Y-0.5*np.log(p)*G
    return np.abs(lhs-rhs).max(), np.abs(P-P2).max(), np.abs(lhs-sq).max()
print("chi4 c=60: |boxed-identity residual|, |P - sum Lambda chi S|, |completed-square residual|:", run(60,chi4))
# DH coefficients and generalized von Mangoldt b(n)
k=(np.sqrt(10-2*np.sqrt(5))-2)/(np.sqrt(5)-1)
a=lambda n: [0,1,k,-k,-1][n%5]
N=12; L=np.zeros(N+1)
for n in range(1,N+1):
    s=a(n)*np.log(n)-sum(L[d]*a(n//d) for d in range(1,n) if n%d==0)
    L[n]=s
print("kappa=",round(k,5)," DH b(n): ", {n:round(L[n],4) for n in range(2,N+1)})
print("check log6*(1+k^2)=",round(np.log(6)*(1+k*k),4), "  b(6)/sqrt6=",round(L[6]/np.sqrt(6),4))
