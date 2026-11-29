"""Adversarial control: positive theta kernel does not imply RH.

Prediction before execution:
1. The explicit uniform lower-factor C_pos is strictly positive.
2. The coefficients (0,1,kappa,-kappa,-1) are a +1 eigenvector of the
   normalized sine transform, so the completed DH function is symmetric.
3. The classical off-line zero near .808517+85.699348i is recovered.
The root computation below is high-precision numerical, not a root certificate.
"""
import json
import mpmath as mp

mp.mp.dps=80
k=(mp.sqrt(10-2*mp.sqrt(5))-2)/(mp.sqrt(5)-1)
a=[mp.mpf(0),mp.mpf(1),k,-k,mp.mpf(-1)]

def dh(s):
    return mp.power(5,-s)*sum(a[r]*mp.zeta(s,mp.mpf(r)/5) for r in range(1,5))

def completed(s):
    return mp.power(5/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*dh(s)

dual=[2/mp.sqrt(5)*(mp.sin(2*mp.pi*m/5)+k*mp.sin(4*mp.pi*m/5)) for m in range(5)]
constant=1-(2+5/(2*mp.pi))*mp.exp(-3*mp.pi/5)
root=mp.findroot(dh,(mp.mpc('.808','85.699'),mp.mpc('.809','85.700')),tol=mp.mpf('1e-72'))
fe_errors=[]
for s in [mp.mpc('.3','2'),mp.mpc('1.2','10'),mp.mpc('.8','85.7')]:
    fe_errors.append(mp.nstr(abs(completed(s)-completed(1-s)),15))
out={
    'kappa':mp.nstr(k,65),
    'positive_lower_factor':mp.nstr(constant,65),
    'sine_transform_max_error':mp.nstr(max(abs(dual[m]-a[m]) for m in range(5)),15),
    'functional_equation_errors':fe_errors,
    'off_line_zero_numeric':{'real':mp.nstr(root.real,65),'imag':mp.nstr(root.imag,65)},
    'root_residual':mp.nstr(abs(dh(root)),15),
    'zero_label':'high_precision_numerical_not_interval_certified',
    'kernel_positive_all_real':'analytic proof via theta tail bound and inversion',
}
assert constant>0
assert root.real>mp.mpf('.8')
assert abs(dh(root))<mp.mpf('1e-70')
print(json.dumps(out,indent=2))
