import mpmath, math
mpmath.mp.dps=40
mpf=mpmath.mpf
beta=lambda s: mpmath.power(4,-s)*(mpmath.zeta(s,mpf(1)/4)-mpmath.zeta(s,mpf(3)/4))
Lam=lambda z: mpmath.re(mpmath.power(4/mpmath.pi,((0.5+1j*z)+1)/2)*mpmath.gamma(((0.5+1j*z)+1)/2)*beta(0.5+1j*z))
GMAX=80; zeros=[]; zprev=Lam(mpf("0.7")); x=mpf("1.0")
while x<GMAX:
    zc=Lam(x)
    if zprev*zc<0: zeros.append(mpmath.findroot(Lam,x-mpf("0.12")))
    zprev=zc; x+=mpf("0.25")
print("zeros up to 80:", len(zeros))
def model(c):
    a=mpf(0.5)*mpmath.log(c); allz=[-z for z in reversed(zeros)]+list(zeros)
    M=int(math.ceil(float(GMAX*a/mpmath.pi))); rng=list(range(-M,M+1)); Nz=len(allz)
    S=mpmath.matrix(Nz,len(rng))
    for i,g in enumerate(allz):
        for j,m in enumerate(rng):
            arg=a*g-m*mpmath.pi; S[i,j]=mpmath.sin(arg)/arg
    G=S.T*S; E,V=mpmath.eigsy(G); idx=min(range(G.rows),key=lambda t:E[t]); v=V[:,idx]; Sv=S*v
    return abs(Sv[Nz//2])/mpmath.sqrt(sum(v[k]**2 for k in range(G.rows)))
import sys
c=int(sys.argv[1]); print(f"c={c}: leak = {mpmath.nstr(model(c),6)}")
