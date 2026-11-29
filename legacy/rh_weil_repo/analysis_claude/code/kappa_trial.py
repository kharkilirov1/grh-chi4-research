"""L2 via trial + gap:  kappa_o >= ( ||J t|| - (2a/pi) * sqrt(2 (Q(t)-mu0)/(mu1-mu0)) )^2  for any unit odd trial t."""
import sys
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c, Nm = int(sys.argv[1]), int(sys.argv[2])
a, B = W.build_Q(c, Nm); aa = W.a2m(a)
Qo = W.to_mp(B[1]); no = Qo.rows
Do = list(range(1, Nm + 1, 2)); De = list(range(0, Nm + 2, 2))
def eig(Msub):
    E, V = mp.eigsy(Msub); idx = sorted(range(len(E)), key=lambda i: E[i]); return [E[i] for i in idx], [[V[r, i] for r in range(V.rows)] for i in idx]
Eo, Vo = eig(Qo); mu0, mu1 = Eo[0], Eo[1]
def Jnorm2(u):
    g = [mp.mpf(0)] * len(De)
    for i, k in enumerate(Do[:len(u)]):
        s = aa / mp.sqrt(2 * k + 1); g[De.index(k + 1)] += u[i] * s / mp.sqrt(2 * k + 3); g[De.index(k - 1)] -= u[i] * s / mp.sqrt(2 * k - 1)
    return mp.fsum(x * x for x in g)
print(f"c={c} Nm={Nm}: mu0={mp.nstr(mu0,6)} mu1={mp.nstr(mu1,6)} mu1/mu0={mp.nstr(mu1/mu0,4)}  kappa_o(true, Nm)={mp.nstr(Jnorm2(Vo[0]),6)}")
for nt in [int(x) for x in sys.argv[3:]]:
    k = len(range(1, nt + 1, 2))
    Es, Vs = eig(mp.matrix([[Qo[i, j] for j in range(k)] for i in range(k)]))
    t = Vs[0] + [mp.mpf(0)] * (no - k)
    tv = mp.matrix(t); Qt = (tv.T * Qo * tv)[0]
    err = mp.sqrt(2 * (Qt - mu0) / (mu1 - mu0))
    kt = Jnorm2(t); bound = (mp.sqrt(kt) - 2 * aa / mp.pi * err) ** 2
    print(f"  trial = Galerkin u0 on degree<={nt}: Q(t)/mu0={mp.nstr(Qt/mu0,6)}  ||u0-t||<={mp.nstr(err,3)}  kappa_t={mp.nstr(kt,6)}  => kappa_o >= {mp.nstr(bound,6)}")
