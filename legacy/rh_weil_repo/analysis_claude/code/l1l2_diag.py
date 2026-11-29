"""Diagnostics for L1 (zero side) and L2 (low frequency) at given c, using chain_c{c}_N{Nm}.json.
L2:  profile of |G(r)|, G = FT(J u0), versus canonical product E_Y(r) = prod_{0<gamma<=Y} (1 - r^2/gamma^2);
     Jensen: for zero density (1/2pi) log(q t/2pi),  log|E(r)| ~ r*I1/(2pi) = -(pi/4) r   (I1 = -pi^2/2).
L1:  Euler-Lagrange  2*sum_{gamma>0} U(gamma) H(gamma) = mu <u,h>  for the minimiser u and any h;
     minimal-norm interpolation of U on low zeros -> constants tau (buffer), eps (high), and the bound
     sqrt(E_low) <= tau*sqrt(E_buf) + eps*sqrt(E_high) + mu*||A^{-1}||*sqrt(E_low)/2 ."""
import sys, json
import mpmath as mp
mp.mp.dps = 50
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json'))
Z = [mp.mpf(z) for z in json.load(open('zeros_chi4_320.json'))]
a = mp.mpf(D['a']); T = mp.pi * c / 2
De = list(range(0, Nm, 2)); Do = list(range(1, Nm + 1, 2))

# Gauss-Legendre nodes on [-a,a]
from flint import arb, ctx
ctx.prec = 200
def a2m(x):
    m, e = x.mid().man_exp(); return mp.mpf((int(m), int(e)))
nodes = []
n = 320
for k in range(n):
    x, w = arb.legendre_p_root(n, k, weight=True)
    nodes.append((a2m(x), a2m(w)))
X = [a * t for t, w in nodes]; Wt = [a * w for t, w in nodes]


def fvals(coef, degs):
    return [mp.fsum(ck * mp.sqrt((2 * k + 1) / (2 * a)) * mp.legendre(k, x / a) for ck, k in zip(coef, degs)) for x in X]


v0 = fvals([mp.mpf(s) for s in D['v0']], De)
gJ = fvals([mp.mpf(s) for s in D['g']], De)
u0 = fvals([mp.mpf(s) for s in D['u']], Do[:len(D['u'])])
FTc = lambda f, r: mp.fsum(w * fx * mp.cos(r * x) for w, fx, x in zip(Wt, f, X))
FTs = lambda f, r: mp.fsum(w * fx * mp.sin(r * x) for w, fx, x in zip(Wt, f, X))
mu, QeJu, l0 = mp.mpf(D['mu']), mp.mpf(D['QeJu']), mp.mpf(D['l0'])
print(f"c={c}  a={mp.nstr(a,6)}  T_c={mp.nstr(T,6)}  zeros used: {len(Z)} up to {mp.nstr(Z[-1],5)}")

# ---------------- L2 ----------------
def E(r, Y):
    return mp.fprod(1 - r * r / g ** 2 for g in Z if g <= Y)
print("L2: envelope of |G(r)|/|G(0)| between consecutive zeros vs canonical product and e^{-pi r/4}")
G0 = FTc(gJ, 0)
pts = [mp.mpf(0)] + [(Z[i] + Z[i + 1]) / 2 for i in range(len(Z) - 1) if Z[i + 1] < 2.2 * T]
for r in pts[:1] + pts[1::max(1, len(pts) // 12)]:
    g = abs(FTc(gJ, r) / G0); e = abs(E(r, T)); e2 = abs(E(r, 1.5 * T))
    print(f"   r={mp.nstr(r,5):>8}  |G/G0|={mp.nstr(g,4):>10}  |E_T|={mp.nstr(e,4):>10}  |E_1.5T|={mp.nstr(e2,4):>10}  e^(-pi r/4)={mp.nstr(mp.exp(-mp.pi*r/4),4)}")
# L2 moment check: <r^2> of |G|^2  (should be 1/kappa_o) and of |E_T|^2 restricted to [0, T]
R = [mp.mpf(i) / 20 for i in range(0, int(20 * 3 * T))]
gg = [FTc(gJ, r) ** 2 for r in R]
num = mp.fsum(r * r * g for r, g in zip(R, gg)); den = mp.fsum(gg)
ee = [E(r, T) ** 2 for r in R if r <= T]; Re = [r for r in R if r <= T]
print(f"   <r^2>_G (r<=3T) = {mp.nstr(num/den,5)}   1/kappa_o (operator) = {mp.nstr(mp.mpf(1)/mp.fsum(mp.mpf(s)**2 for s in D['g']),5)}   <r^2>_(E_T^2, r<=T) = {mp.nstr(mp.fsum(r*r*e for r,e in zip(Re,ee))/mp.fsum(ee),5)}")
half = [r for r, g in zip(R, gg) if mp.fsum(gg[:R.index(r) + 1]) >= den / 2][0]
print(f"   median frequency of |G|^2: {mp.nstr(half,4)}   mass fraction |r|<=gamma_1: {mp.nstr(mp.fsum(g for r,g in zip(R,gg) if r<=Z[0])/den,5)}")

# ---------------- L1 ----------------
print("L1: Euler-Lagrange + minimal-norm interpolation (odd problem, U = FT(u0), sine kernels)")
Uz = [FTs(u0, g) for g in Z]   # |U(gamma)| (U is i*this)
def Agram(g1, g2, kind):
    s = lambda d: a * 2 if d == 0 else 2 * mp.sin(d * a) / d
    return (s(g1 - g2) - s(g1 + g2)) / 2 if kind == 's' else (s(g1 - g2) + s(g1 + g2)) / 2
tot = 2 * mp.fsum(x * x for x in Uz)
print(f"   2*sum_(gamma<=320)|U|^2 / mu = {mp.nstr(tot/mu,6)}   (tail beyond 320 missing)")
for th0, th1 in ((0.5, 1.0), (0.75, 1.25), (1.0, 1.5)):
    Y0, Y1 = th0 * T, th1 * T
    L = [i for i, g in enumerate(Z) if g <= Y0]; Bf = [i for i, g in enumerate(Z) if Y0 < g <= Y1]; Hh = [i for i, g in enumerate(Z) if g > Y1]
    if not L:
        continue
    A = mp.matrix([[Agram(Z[i], Z[j], 's') for j in L] for i in L]); Ai = A ** -1
    d = mp.matrix([Uz[i] for i in L]); al = Ai * d
    Hv = lambda i: mp.fsum(al[k] * Agram(Z[i], Z[L[k]], 's') for k in range(len(L)))
    lhs = 2 * mp.fsum(Uz[i] * Hv(i) for i in range(len(Z)))
    rhs = mu * mp.fsum(al[k] * d[k] for k in range(len(L)))
    def opnorm(rows):
        if not rows:
            return mp.mpf(0)
        Mx = mp.matrix([[Agram(Z[i], Z[L[k]], 's') for k in range(len(L))] for i in rows]) * Ai
        return mp.sqrt(max(mp.eigsy(Mx.T * Mx)[0]))
    tau, eps = opnorm(Bf), opnorm(Hh)
    Elow = 2 * mp.fsum(Uz[i] ** 2 for i in L); Ebuf = 2 * mp.fsum(Uz[i] ** 2 for i in Bf); Ehi = mu - Elow - Ebuf
    bound = (tau * mp.sqrt(Ebuf) + eps * mp.sqrt(Ehi)) / (1 - mu * mp.norm(Ai, 2) / 2)
    print(f"   Y0={th0}T,Y1={th1}T: #low={len(L)} #buf={len(Bf)}  E-L check lhs/rhs={mp.nstr(lhs/rhs,6)}  tau={mp.nstr(tau,4)} eps={mp.nstr(eps,4)} ||A^-1||={mp.nstr(mp.norm(Ai,2),3)}")
    print(f"        E_low/mu={mp.nstr(Elow/mu,4)}  E_buf/mu={mp.nstr(Ebuf/mu,4)}  bound sqrt(E_low)<= {mp.nstr(bound/mp.sqrt(mu),4)}*sqrt(mu)  (actual {mp.nstr(mp.sqrt(Elow/mu),4)})")
    g1 = Z[0]
    G2 = 1 / ((Elow / mu) / g1 ** 2 + 1 / Y0 ** 2)
    G2b = 1 / ((bound ** 2 / mu) / g1 ** 2 + 1 / Y0 ** 2)
    print(f"        => Gamma_o >= {mp.nstr(mp.sqrt(G2),4)} (actual E_low)  >= {mp.nstr(mp.sqrt(G2b),4)} (from bound, E_buf/E_high actual)   true Gamma_o={mp.nstr(mp.sqrt(mu/QeJu),5)}")
