import mpmath, math
mpmath.mp.dps=44
mpf=mpmath.mpf
beta=lambda s: mpmath.power(4,-s)*(mpmath.zeta(s,mpf(1)/4)-mpmath.zeta(s,mpf(3)/4))
Lam=lambda z: mpmath.re(mpmath.power(4/mpmath.pi,((0.5+1j*z)+1)/2)*mpmath.gamma(((0.5+1j*z)+1)/2)*beta(0.5+1j*z))
GMAX=50; zeros=[]; zprev=Lam(mpf("0.7")); x=mpf("1.0")
while x<GMAX:
    zc=Lam(x)
    if zprev*zc<0: zeros.append(mpmath.findroot(Lam,x-mpf("0.12")))
    zprev=zc; x+=mpf("0.25")
print("chi4 zeros found:", len(zeros), "first:", [mpmath.nstr(z,6) for z in zeros[:4]])
def model(c):
    a=mpf(0.5)*mpmath.log(c)
    allz=[-z for z in reversed(zeros)]+list(zeros)
    M=int(math.ceil(float(GMAX*a/mpmath.pi))); rng=list(range(-M,M+1))
    Nz=len(allz)
    S=mpmath.matrix(Nz,len(rng))
    for i,g in enumerate(allz):
        for j,m in enumerate(rng):
            arg=a*g-m*mpmath.pi; S[i,j]=mpmath.sin(arg)/arg
    G=S.T*S; E,V=mpmath.eigsy(G)
    idx=min(range(G.rows),key=lambda t:E[t]); v=V[:,idx]; Sv=S*v
    nv=mpmath.sqrt(sum(v[k]**2 for k in range(G.rows)))
    return abs(Sv[Nz//2])/nv
res={}
for c in [7,9]:
    res[c]=model(c); print(f"c={c}: leak@gamma_1 = {mpmath.nstr(res[c],5)}")
r=(float(mpmath.log(res[7]))-float(mpmath.log(res[9])))/2
print(f"\n sinc-model rate = {r:.3f}   ENGINE kappa(chi4) ~ 2.95")
print(" if these match -> rate is pure sinc/zeros geometry, NO primes (concentration theory)")
