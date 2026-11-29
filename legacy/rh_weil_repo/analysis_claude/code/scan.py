import sys, time, json
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 400; mp.mp.prec = ctx.prec
c = int(sys.argv[1]); N = int(sys.argv[2])
t0 = time.time()
a, B = W.build_Q(c, N)
t1 = time.time()
Ee, Ve = W.eig_parity(B[0]); Eo, Vo = W.eig_parity(B[1])
t2 = time.time()
be = W.boundary_vals(Ve, a, 0, N); bo = W.boundary_vals(Vo, a, 1, N)
aa = W.a2m(a); T = mp.pi * c / 2
l0, l1, l2, mu = Ee[0], Ee[1], Ee[2], Eo[0]
m0, m1 = Ve[0][0], Ve[1][0]
gm = l0 + (m0 / m1) * mp.sqrt(l0 * l1)
Do = list(range(1, N + 1, 2)); De = list(range(0, N + 1, 2))
u = Vo[0]; g = [mp.mpf(0)] * len(De)
for i, k in enumerate(Do):
    s = aa / mp.sqrt(2 * k + 1)
    g[De.index(k + 1)] += u[i] * s / mp.sqrt(2 * k + 3)
    g[De.index(k - 1)] -= u[i] * s / mp.sqrt(2 * k - 1)
gv = mp.matrix(g); Qg = (gv.T * W.to_mp(B[0]) * gv)[0]; kJ = mp.fsum(x * x for x in g)
Gam = mp.sqrt(mu / Qg)
out = dict(c=c, N=N, l0e=l0, l1e=l1, l2e=l2, l0o=mu, l1o=Eo[1], m0=m0, m1=m1, v0a=be[0], v1a=be[1], v2a=be[2], u0a=bo[0],
           kJ=kJ, rho=Qg / kJ / l0, Gam=Gam)
print(f"c={c} N={N} build {t1-t0:.0f}s eig {t2-t1:.0f}s")
print(f"  lam0e={mp.nstr(l0,8)}  lam0o={mp.nstr(mu,8)}  lam1e={mp.nstr(l1,8)}  lam2e={mp.nstr(l2,6)}  min>0: {l0>0}")
print(f"  lam0o/lam0e={mp.nstr(mu/l0,7)} (/c^2={mp.nstr(mu/l0/c**2,5)})  lam1e/lam0e={mp.nstr(l1/l0,7)} (/T^4={mp.nstr(l1/l0/T**4,5)})  lam1e/lam0o={mp.nstr(l1/mu,6)}")
print(f"  176c^2e^(-pi c)/sqrt(log c) / lam0e = {mp.nstr(176*c**2*mp.exp(-mp.pi*c)/mp.sqrt(mp.log(c))/l0,6)}")
print(f"  m0={mp.nstr(m0,7)} m1={mp.nstr(m1,7)}  geo-mean law: [l0+(m0/m1)sqrt(l0 l1)]/lam0o = {mp.nstr(gm/mu,8)}")
print(f"  (v1(a)/v0(a))^2 / (lam1/lam0) = {mp.nstr((be[1]/be[0])**2/(l1/l0),6)}   (v2/v0)^2/(l2/l0) = {mp.nstr((be[2]/be[0])**2/(l2/l0),6)}")
print(f"  kappa_J={mp.nstr(kJ,7)}  rho_e/lam0e={mp.nstr(Qg/kJ/l0,7)}  Gamma_eff/T_c={mp.nstr(Gam/T,7)}  Gamma^2*kappa_J={mp.nstr(Gam**2*kJ,7)}")
json.dump({k: (mp.nstr(v, 30) if not isinstance(v, int) else v) for k, v in out.items()}, open(f'res_c{c}_N{N}.json', 'w'))
