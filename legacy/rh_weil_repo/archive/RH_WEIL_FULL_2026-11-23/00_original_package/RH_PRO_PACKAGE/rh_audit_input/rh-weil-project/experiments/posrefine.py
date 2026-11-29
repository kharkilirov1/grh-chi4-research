# Direction 1: refine the global minimum of Psi to pin the margin. Self-contained.
import mpmath, math, bisect
mpmath.mp.dps=24; mpf=mpmath.mpf; Q=mpf(1)/4
def sieve_pp(Nmax):
    s=bytearray([1])*(Nmax+1); s[0]=s[1]=0
    for p in range(2,int(Nmax**0.5)+1):
        if s[p]:
            for r in range(p*p,Nmax+1,p): s[r]=0
    out=[]
    for p in range(2,Nmax+1):
        if s[p]:
            lp=mpmath.log(p); pk=p
            while pk<=Nmax: out.append((pk,lp/mpmath.sqrt(pk),mpmath.log(pk))); pk*=p
    return out
Nmax=int(math.e**14.2); pp=sorted(sieve_pp(Nmax))
ns=[x[0] for x in pp]; coef=[x[1] for x in pp]; logn=[x[2] for x in pp]
psi3c=(mpmath.digamma(Q)-mpmath.log(mpmath.pi))/2; psi4_C=Q*mpmath.polygamma(1,Q)
def Psi(t):
    t=mpf(t); term1=4*(mpmath.e**(t/2)+mpmath.e**(-t/2)-2)
    k=bisect.bisect_right(ns,float(mpmath.e**t)+1e-9); s=sum(coef[i]*(t-logn[i]) for i in range(k))
    return term1 - s + t*psi3c + psi4_C - Q*mpmath.e**(-t/2)*mpmath.lerchphi(mpmath.e**(-2*t),2,Q)
best=(None,mpf(10))
for i in range(int(7.5/0.02),int(14.0/0.02)+1):
    t=round(i*0.02,3); v=Psi(t)
    if v<best[1]: best=(t,v)
a,b=best[0]-0.02,best[0]+0.02; gr=(math.sqrt(5)-1)/2; c,d=b-gr*(b-a),a+gr*(b-a)
for _ in range(25):
    if Psi(c)<Psi(d): b=d
    else: a=c
    c,d=b-gr*(b-a),a+gr*(b-a)
tm=(a+b)/2
print(f"refined global min: Psi_min = {mpmath.nstr(Psi(tm),7)} at t = {tm:.4f}  (report 0.0275 @ 8.04)")
