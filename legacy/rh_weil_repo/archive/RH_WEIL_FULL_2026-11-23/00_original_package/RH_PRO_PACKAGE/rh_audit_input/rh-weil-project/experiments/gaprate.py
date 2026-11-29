import mpmath, math
from chimod import assemble_chi
mpmath.mp.dps=40
def eps0(c,band): return assemble_chi(c,band,40)["eps0"]
print("band check c=16 (does eps0 saturate?):")
for b in [30,40,50]:
    print(f"  band={b}: eps0={mpmath.nstr(eps0(16,b),12)}")
einf=eps0(34,42)
print(f"\neps0(c=34) [proxy for eps0(inf)] = {mpmath.nstr(einf,12)}")
print("\n c    eps0(c)           gap=eps0(c)-eps0_inf     rate=-dln(gap)/dc")
pts=[]
for c in [10,13,16,19]:
    e=eps0(c,42); g=e-einf; pts.append((c,float(mpmath.log(abs(g)))))
    line=f" {c:>2}  {mpmath.nstr(e,10)}   {mpmath.nstr(g,5)}"
    print(line)
print()
for i in range(len(pts)-1):
    c0,l0=pts[i]; c1,l1=pts[i+1]
    print(f"   c{c0}->{c1}: rate={-(l1-l0)/(c1-c0):.4f}")
print(f"\n if rate ~ 2.95 = kappa_meas  -> eigenvalue & zero SAME order (first-order)")
print(f" if rate ~ 5.90 = 2*kappa_meas -> zero ~ sqrt(gap) picture")
