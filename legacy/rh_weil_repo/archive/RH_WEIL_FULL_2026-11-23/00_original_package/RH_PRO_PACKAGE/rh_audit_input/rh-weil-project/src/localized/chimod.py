import math, mpmath
mpf=mpmath.mpf
def chi4(n):
    r=n%4; return 1 if r==1 else (-1 if r==3 else 0)
def assemble_chi(lam2,band_z,dps=24):
    mpmath.mp.dps=dps; L=mpmath.log(lam2)
    BND=(mpmath.euler+mpmath.log(4*mpmath.pi)+mpmath.log(4)-mpmath.log((mpmath.e**L+1)/(mpmath.e**L-1)))/2
    Mx=int(math.floor(lam2+1e-9)); sv=[True]*(Mx+1); sv[0]=sv[1]=False
    for p in range(2,int(Mx**0.5)+1):
        if sv[p]:
            for r in range(p*p,Mx+1,p): sv[r]=False
    KP,W=[],[]
    for p in range(2,Mx+1):
        if sv[p]:
            lp=mpmath.log(p); pk=p; k=1
            while pk<=Mx:
                c=chi4(p)**k
                if c!=0: KP.append(pk); W.append(c*lp/mpmath.sqrt(mpf(pk)))
                pk*=p; k+=1
    Tn=[mpmath.log(mpf(k)) for k in KP]
    N=int(band_z*float(L)/(2*math.pi))+5; w=2*mpmath.pi/L
    GR=lambda y: mpmath.e**(-y/2)/(mpmath.e**y-mpmath.e**(-y))
    Ac=[];Acy=[];As=[];pS=[];pC=[];pY=[]
    for k in range(N+1):
        a=w*k
        As.append(mpmath.quad(lambda y: mpmath.sin(a*y)*GR(y),[0,L]))
        Ac.append(mpmath.quad(lambda y:(mpmath.cos(a*y)-1)*GR(y),[0,L]))
        Acy.append(mpmath.quad(lambda y: y*mpmath.cos(a*y)*GR(y),[0,L]))
        pS.append(sum(W[j]*mpmath.sin(a*Tn[j]) for j in range(len(KP))))
        pC.append(sum(W[j]*mpmath.cos(a*Tn[j]) for j in range(len(KP))))
        pY.append(sum(W[j]*Tn[j]*mpmath.cos(a*Tn[j]) for j in range(len(KP))))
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
            for _ in range(80):
                m=(a+b)/2
                if gv[i]*g(m)<=0: b=m
                else: a=m
            out.append((a+b)/2)
    return sorted(out)
