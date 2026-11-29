import mpmath, math
mpmath.mp.dps=30
mpf=mpmath.mpf
beta=lambda s: mpmath.power(4,-s)*(mpmath.zeta(s,mpf(1)/4)-mpmath.zeta(s,mpf(3)/4))
Lam=lambda s: mpmath.power(4/mpmath.pi,(s+1)/2)*mpmath.gamma((s+1)/2)*beta(s)
# check Lambda real on critical line
print("Lam(0.5+5i) =", mpmath.nstr(Lam(0.5+5j),6), " (should be ~real)")
def phi(u):
    f=lambda z: mpmath.re(Lam(0.5+1j*z))*mpmath.cos(z*u)
    return mpmath.quad(f,[0,10,25,45])/mpmath.pi
print("\n  u     e^(2u)      |phi(u)|        -dln|phi|/d(e^2u)")
prev=None
for u in [0.8,1.0,1.2,1.4]:
    p=phi(u); e2u=math.exp(2*u); lp=float(mpmath.log(abs(p)))
    line=f"  {u:.1f}   {e2u:7.3f}   {mpmath.nstr(abs(p),5):>12}"
    if prev:
        u0,e0,l0=prev; line+=f"      {-(lp-l0)/(e2u-e0):.4f}"
    print(line); prev=(u,e2u,lp)
print(f"\n saddle predicts rate = pi/4 = {math.pi/4:.4f}  ;  measured kappa(zero) = 2.95")
