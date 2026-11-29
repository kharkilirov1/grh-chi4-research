# Probe of Target I (does c_a * v_hat_a converge to xi?). NEGATIVE result:
# the true entire v_hat_a carries a finite-window 2pi/L oscillation, so pointwise
# convergence on a compact FAILS and successive differences do NOT contract.
# Conclusion: (star) lives in the de Branges norm, not uniform-on-compacts.
# Run:  cd ../src/localized && PYTHONPATH=. python3 ../../experiments/limit_probe.py
import mpmath
from chimod import assemble_chi
mpf=mpmath.mpf; DPS=44
def Lam(z):
    s=mpf("0.5")+1j*z
    beta=mpmath.power(4,-s)*(mpmath.zeta(s,mpf(1)/4)-mpmath.zeta(s,mpf(3)/4))
    return mpmath.re(mpmath.power(4/mpmath.pi,(s+1)/2)*mpmath.gamma((s+1)/2)*beta)
def V(z,xi,poles,L):   # true entire transform: (e^{izL}-1)*sum xi/(z+poles)
    return (mpmath.e**(1j*z*L)-1)*sum(xi[t]/(z+poles[t]) for t in range(len(xi)))
z0=mpf(2); zs=[mpf("0.7"),mpf("1.4"),mpf("3.1"),mpf("4.3"),mpf("7.5"),mpf("8.6")]
mpmath.mp.dps=DPS; Lt=[Lam(z)/Lam(z0) for z in zs]; prev=None
print(" c    c_a=Lam(z0)/V(z0)      E_a(|V~ - Lambda~|)   D_a(successive)")
for c in [8,11,15,21]:
    d=assemble_chi(c,40,DPS); xi,poles=d["xi"],d["poles"]; L=mpmath.log(c)
    v0=V(z0,xi,poles,L); Vt=[V(z,xi,poles,L)/v0 for z in zs]
    E=max(abs(Vt[j]-Lt[j]) for j in range(len(zs)))
    line=f" {c:>2}  {mpmath.nstr(Lam(z0)/v0,7):>20}   {mpmath.nstr(E,4):>10}"
    if prev is not None: line+=f"     {mpmath.nstr(max(abs(Vt[j]-prev[j]) for j in range(len(zs))),4)}"
    print(line); prev=Vt
print("=> E_a grows, c_a wanders, D_a flat: naive pointwise convergence FAILS (window oscillation).")
