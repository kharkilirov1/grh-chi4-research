# Direction 1: independent arithmetic-side positivity scan of Psi on [0.1,16].
# Non-circular (primes only). Finds global min / margin. Self-contained.
import mpmath, math, bisect
mpmath.mp.dps=22; mpf=mpmath.mpf; Q=mpf(1)/4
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
Tmax=16.0; Nmax=int(math.e**Tmax)
print(f"sieving prime powers to e^{Tmax:.0f} = {Nmax:,} ...")
pp=sorted(sieve_pp(Nmax)); ns=[x[0] for x in pp]; coef=[x[1] for x in pp]; logn=[x[2] for x in pp]
psi3c=(mpmath.digamma(Q)-mpmath.log(mpmath.pi))/2; psi4_C=Q*mpmath.polygamma(1,Q)
def Psi(t):
    t=mpf(t); term1=4*(mpmath.e**(t/2)+mpmath.e**(-t/2)-2)
    k=bisect.bisect_right(ns,float(mpmath.e**t)+1e-9); s=sum(coef[i]*(t-logn[i]) for i in range(k))
    return term1 - s + t*psi3c + psi4_C - Q*mpmath.e**(-t/2)*mpmath.lerchphi(mpmath.e**(-2*t),2,Q)
vals=[(round(0.1*i,3),Psi(round(0.1*i,3))) for i in range(1,161)]
mn=min(vals,key=lambda x:x[1])
print(f"[0.1,16] step .1:  all>0: {all(v>0 for _,v in vals)}   min={mpmath.nstr(mn[1],6)} at t={mn[0]}")
print(" deepest 6 (dips spread, no trend to 0):")
for t,v in sorted(vals,key=lambda x:x[1])[:6]: print(f"   t={t:>5}  Psi={mpmath.nstr(v,6)}")
