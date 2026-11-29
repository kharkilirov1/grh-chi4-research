import math, mpmath
mpf=mpmath.mpf
# Elliptic curve 11a1: y^2 + y = x^3 - x^2 - 10x - 20  (weight-2 newform, conductor 11)
def legendre(a,p):
    a%=p
    if a==0: return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1
def a_p(p):
    if p==2: return -2
    if p==11: return 1
    s=0
    for x in range(p):
        R=(x*x*x - x*x - 10*x - 20)%p
        s+=legendre((1+4*R)%p, p)
    return -s
def assemble_deg2(lam2,band_z,dps=26):
    mpmath.mp.dps=dps; L=mpmath.log(lam2)
    BND=(mpmath.euler+mpmath.log(4*mpmath.pi)+mpmath.log(11)-mpmath.log((mpmath.e**L+1)/(mpmath.e**L-1)))/2
    Mx=int(math.floor(lam2+1e-9)); sv=[True]*(Mx+1); sv[0]=sv[1]=False
    for p in range(2,int(Mx**0.5)+1):
        if sv[p]:
            for r in range(p*p,Mx+1,p): sv[r]=False
    KP,W=[],[]
    for p in range(2,Mx+1):
        if sv[p]:
            ap=a_p(p); lp=mpmath.log(p)
            if p==11:                             # BAD prime (p | conductor): degree-1 Euler factor
                afb=mpf(ap)/mpmath.sqrt(p)         # analytic a_hat_p ; Lambda_f(p^k)=a_hat_p^k log p
                pk,k=p,1                           # (coincides with Satake s_1 at k=1; differs only k>=2)
                while pk<=Mx:
                    KP.append(pk); W.append((afb**k)*lp/mpmath.sqrt(mpf(pk)))
                    pk*=p; k+=1
            else:                                 # GOOD prime: degree-2 Satake, s_k=af*s_{k-1}-s_{k-2}
                af=mpf(ap)/mpmath.sqrt(p)          # analytic normalization, |af|<=2
                s_prev2,s_prev1=mpf(2),af         # s_0=2, s_1=af
                pk,k=p,1; sk=af
                while pk<=Mx:
                    KP.append(pk); W.append(sk*lp/mpmath.sqrt(mpf(pk)))
                    pk*=p; k+=1
                    s_next=af*s_prev1-s_prev2
                    s_prev2,s_prev1=s_prev1,s_next; sk=s_prev1
    Tn=[mpmath.log(mpf(k)) for k in KP]
    N=int(band_z*float(L)/(2*math.pi))+5; w=2*mpmath.pi/L
    GR=lambda y: 1/(mpmath.e**y-1)                 # degree-2 archimedean kernel (Gamma(s+1/2))
    Ac=[];Acy=[];As=[];pS=[];pC=[];pY=[]
    for k in range(N+1):
        b=w*k
        As.append(mpmath.quad(lambda y: mpmath.sin(b*y)*GR(y),[0,L]))
        Ac.append(mpmath.quad(lambda y:(mpmath.cos(b*y)-1)*GR(y),[0,L]))
        Acy.append(mpmath.quad(lambda y: y*mpmath.cos(b*y)*GR(y),[0,L]))
        pS.append(sum(W[j]*mpmath.sin(b*Tn[j]) for j in range(len(KP))))
        pC.append(sum(W[j]*mpmath.cos(b*Tn[j]) for j in range(len(KP))))
        pY.append(sum(W[j]*Tn[j]*mpmath.cos(b*Tn[j]) for j in range(len(KP))))
    sgn=lambda k:(k>0)-(k<0)
    def Qe(n,m):
        if n==m:
            an=abs(n); arch=2*(Ac[an]+BND)-(2/L)*Acy[an]; prime=2*pC[an]-(2/L)*pY[an]; return -arch-prime
        d=mpmath.pi*(n-m)
        return -((sgn(m)*As[abs(m)]-sgn(n)*As[abs(n)])/d)-((sgn(m)*pS[abs(m)]-sgn(n)*pS[abs(n)])/d)
    NS=list(range(-N,N+1)); K=len(NS); Q=mpmath.matrix(K,K)
    for i in range(K):
        for j in range(i,K): v=Qe(NS[i],NS[j]); Q[i,j]=v; Q[j,i]=v
    P=mpmath.matrix(K,N+1); P[NS.index(0),0]=mpf(1)
    for qq in range(1,N+1): P[NS.index(qq),qq]=1/mpmath.sqrt(2); P[NS.index(-qq),qq]=1/mpmath.sqrt(2)
    Qev=P.T*Q*P; E,V=mpmath.eigsy(Qev); idx=min(range(Qev.rows),key=lambda t:E[t]); xi=P*V[:,idx]
    return {"xi":[xi[t] for t in range(K)],"poles":[w*NS[t] for t in range(K)],"eps0":E[idx],"n_primes":len(KP)}
def extract(xi,poles,scan):
    g=lambda z: sum(xi[t]/(z-poles[t]) for t in range(len(xi)))
    st=mpf("0.04"); n=int((scan-0.5)/0.04); zs=[mpf("0.5")+i*st for i in range(n)]; gv=[g(z) for z in zs]; out=[]
    for i in range(len(zs)-1):
        if gv[i]*gv[i+1]<0 and not any(zs[i]<p<zs[i+1] for p in poles):
            a,b=zs[i],zs[i+1]
            for _ in range(90):
                m=(a+b)/2
                if gv[i]*g(m)<=0: b=m
                else: a=m
            out.append((a+b)/2)
    return sorted(out)
