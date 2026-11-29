import sys, json
import mpmath as mp
from flint import arb, ctx
mp.mp.dps = 40; ctx.prec = 160
def a2m(x):
    m, e = x.mid().man_exp(); return mp.mpf((int(m), int(e)))
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json')); a = mp.mpf(D['a']); T = mp.pi * c / 2
De = list(range(0, Nm, 2)); Do = list(range(1, Nm + 1, 2))
n = 320
nodes = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]
X = [a * a2m(x) for x, w in nodes]; Wt = [a * a2m(w) for x, w in nodes]
fv = lambda coef, degs: [mp.fsum(mp.mpf(ck) * mp.sqrt((2 * k + 1) / (2 * a)) * mp.legendre(k, x / a) for ck, k in zip(coef, degs)) for x in X]
u0 = fv(D['u'], Do[:len(D['u'])]); gs = fv(D['gs'], De[1:])
FTs = lambda f, r: mp.fsum(w * fx * mp.sin(r * x) for w, fx, x in zip(Wt, f, X))
FTc = lambda f, r: mp.fsum(w * fx * mp.cos(r * x) for w, fx, x in zip(Wt, f, X))
dr = mp.mpf(1) / 10
R = [dr * (i + mp.mpf(1) / 2) for i in range(int(4 * T / dr))]
U2 = [FTs(u0, r) ** 2 for r in R]; G2 = [FTc(gs, r) ** 2 for r in R]
# Plancherel totals: int_0^inf |F|^2 dr = pi * ||f||^2  (even/odd real f)
nu2 = mp.fsum(w * x * x for w, x in zip(Wt, u0)); ng2 = mp.fsum(w * x * x for w, x in zip(Wt, gs))
print(f"c={c}: Plancherel check  sum|U|^2 dr / (pi||u0||^2) = {mp.nstr(mp.fsum(U2)*dr/(mp.pi*nu2),6)}   same for G*: {mp.nstr(mp.fsum(G2)*dr/(mp.pi*ng2),6)}  (grid to 4T)")
for Rc in (1, 2, 3, 6.0209489, 10.24377):
    fu = mp.fsum(x for r, x in zip(R, U2) if r <= Rc) * dr / (mp.pi * nu2)
    fg = mp.fsum(x for r, x in zip(R, G2) if r <= Rc) * dr / (mp.pi * ng2)
    print(f"   mass fraction in |r|<={Rc}:  U0 (odd ground) {mp.nstr(fu,5)}   G* (even min on e0-perp) {mp.nstr(fg,5)}   => kappa >= eta/R^2: {mp.nstr(fu/Rc**2,4)} / {mp.nstr(fg/Rc**2,4)}")
