"""J-factorisation chain  lam0e -> lam0o -> nu0 <= lam1e  (each step = one derivative)."""
import sys, json, time
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c = int(sys.argv[1]); Nm = int(sys.argv[2])  # Nm odd: even block 0..Nm-1, odd block 1..Nm
assert Nm % 2 == 1
t0 = time.time()
a, B = W.build_Q(c, Nm)
aa = W.a2m(a); T = mp.pi * c / 2
Qe = W.to_mp(B[0]); Qo = W.to_mp(B[1])
De = list(range(0, Nm, 2)); Do = list(range(1, Nm + 1, 2))
ne, no = len(De), len(Do)
def eigs(A):
    E, V = mp.eigsy(A)
    idx = sorted(range(len(E)), key=lambda i: E[i])
    return [E[i] for i in idx], [[V[r, i] for r in range(V.rows)] for i in idx]
Ee, Ve = eigs(Qe); Eo, Vo = eigs(Qo)
# --- step 1: odd ground state on degrees 1..Nm-2, J u in even 0..Nm-1
Qo_s = mp.matrix([[Qo[i, j] for j in range(no - 1)] for i in range(no - 1)])
Es, Vs = eigs(Qo_s); mu, u = Es[0], Vs[0]
g = [mp.mpf(0)] * ne
for i, k in enumerate(Do[:-1]):
    s = aa / mp.sqrt(2 * k + 1)
    g[De.index(k + 1)] += u[i] * s / mp.sqrt(2 * k + 3)
    g[De.index(k - 1)] -= u[i] * s / mp.sqrt(2 * k - 1)
gv = mp.matrix(g); QeJu = (gv.T * Qe * gv)[0]; kap_o = mp.fsum(x * x for x in g)
Gam_o2 = mu / QeJu; rho_e = QeJu / kap_o
# --- step 2: even minimiser on e0-perp (degrees 2..Nm-1), J* g in odd 1..Nm
Qe_p = mp.matrix([[Qe[i, j] for j in range(1, ne)] for i in range(1, ne)])
Ep, Vp = eigs(Qe_p); nu, gs = Ep[0], Vp[0]
h = [mp.mpf(0)] * no
for i, k in enumerate(De[1:]):
    s = -aa / mp.sqrt(2 * k + 1)   # J* phi_k = -int_0^s phi_k
    h[Do.index(k + 1)] += gs[i] * s / mp.sqrt(2 * k + 3)
    h[Do.index(k - 1)] -= gs[i] * s / mp.sqrt(2 * k - 1)
hv = mp.matrix(h); QoJs = (hv.T * Qo * hv)[0]; kap_s = mp.fsum(x * x for x in h)
Gam_s2 = nu / QoJs; rho_o = QoJs / kap_s
l0, l1, m0 = Ee[0], Ee[1], Eo[0]
print(f"c={c} Nm={Nm} ({time.time()-t0:.0f}s)  lam0e={mp.nstr(l0,7)} lam0o={mp.nstr(m0,7)} (sub {mp.nstr(mu,7)}) nu0={mp.nstr(nu,7)} lam1e={mp.nstr(l1,7)}")
print(f" step1 even->odd: lam0o/lam0e={mp.nstr(mu/l0,7)} = Gam^2*kap*(rho/lam0e) = {mp.nstr(Gam_o2,6)}*{mp.nstr(kap_o,6)}*{mp.nstr(rho_e/l0,6)}")
print(f"        Gam_o/T_c={mp.nstr(mp.sqrt(Gam_o2)/T,6)}  bound Gam^2*kap={mp.nstr(Gam_o2*kap_o,7)}  (Gam^2*kap-1)/c^2={mp.nstr((Gam_o2*kap_o-1)/c**2,6)}")
print(f" step2 odd->even_perp: nu0/lam0o={mp.nstr(nu/mu,7)} = {mp.nstr(Gam_s2,6)}*{mp.nstr(kap_s,6)}*{mp.nstr(rho_o/mu,6)}   Gam_s/T_c={mp.nstr(mp.sqrt(Gam_s2)/T,6)}  bound Gam^2*kap={mp.nstr(Gam_s2*kap_s,7)}")
print(f" Cauchy: lam1e/nu0={mp.nstr(l1/nu,6)} (>=1)   lam1e/lam0o={mp.nstr(l1/mu,6)}   kap thresholds 1/gamma1^2=0.02758")
json.dump(dict(c=c, Nm=Nm, a=mp.nstr(aa, 40), u=[mp.nstr(x, 60) for x in u], g=[mp.nstr(x, 60) for x in g], mu=mp.nstr(mu, 40),
               QeJu=mp.nstr(QeJu, 40), l0=mp.nstr(l0, 40), gs=[mp.nstr(x, 60) for x in gs], h=[mp.nstr(x, 60) for x in h],
               nu=mp.nstr(nu, 40), QoJs=mp.nstr(QoJs, 40), v0=[mp.nstr(x, 60) for x in Ve[0]]), open(f'chain_c{c}_N{Nm}.json', 'w'))
