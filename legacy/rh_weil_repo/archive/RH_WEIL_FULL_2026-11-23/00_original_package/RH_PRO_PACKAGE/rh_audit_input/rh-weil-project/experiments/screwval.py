# Line B validation: screw-function fingerprints + non-circular explicit-formula check.
# Run:  cd ../src/screw && PYTHONPATH=. python3 ../../experiments/screwval.py
import mpmath
from rh_weil_screw import g_arith, neg_g_zeros
mpmath.mp.dps=30
print("Psi(0) = -g_arith(0) =", mpmath.nstr(-g_arith(0),5), " (should be 0)")
t=mpmath.mpf("0.464002")
print(f"Psi(0.464002) = {mpmath.nstr(-g_arith(t),8)}   (report: 0.0396618)")
print(f"Psi(log 2)    = {mpmath.nstr(-g_arith(mpmath.log(2)),6)}   (report: 0.0636 > 0)")
K=200; gammas=[mpmath.im(mpmath.zetazero(k)) for k in range(1,K+1)]
print("\n t   Psi_arith        Psi_zeroside(K=200)   residual(=+tail, t-independent)")
for t in [1,2,3,5]:
    pa=-g_arith(t); zs=neg_g_zeros(t,gammas)
    print(f" {t}  {mpmath.nstr(pa,9):>12}  {mpmath.nstr(zs,9):>12}   {mpmath.nstr(pa-zs,3)}")
