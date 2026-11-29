"""Lemma A check: <b,u> computed two independent ways.
 (1) from Weil-form values:   <b,u> = Q(e0, Ju) + Q(t, u)/sqrt(2a)
 (2) from the exterior kernel only:
     <b,u> = sqrt(2a) * [ -1/2 int u(y) W(a+y) dy  -  sum_{n<c} Lambda(n)chi(n)/sqrt(n) * (Ju)(-a+log n) ],
     W(r) = int_r^inf e^{-x/2}/sinh x dx = 2(atanh e^{-r/2} - atan e^{-r/2}).   (Ju)(t)=int_{-a}^t u."""
import sys
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c = int(sys.argv[1]); N = int(sys.argv[2]); assert N % 2 == 0
a, B = W.build_Q(c, N)
aa = W.a2m(a)
Qe, Qo = W.to_mp(B[0]), W.to_mp(B[1])
De = list(range(0, N + 1, 2)); Do = list(range(1, N, 2))
def Jmap(u):
    g = [mp.mpf(0)] * len(De)
    for i, k in enumerate(Do):
        s = aa / mp.sqrt(2 * k + 1)
        g[De.index(k + 1)] += u[i] * s / mp.sqrt(2 * k + 3)
        g[De.index(k - 1)] -= u[i] * s / mp.sqrt(2 * k - 1)
    return g
def ev(coef, degs, x):
    return mp.fsum(ck * mp.sqrt((2 * k + 1) / (2 * aa)) * mp.legendre(k, x / aa) for ck, k in zip(coef, degs) if ck != 0)
Wf = lambda r: 2 * (mp.atanh(mp.exp(-r / 2)) - mp.atan(mp.exp(-r / 2)))
E, V = mp.eigsy(Qo); i0 = min(range(len(E)), key=lambda i: E[i]); u0 = [V[r, i0] for r in range(V.rows)]
tests = {'phi_1': [1 if k == 1 else 0 for k in Do], 'phi_3': [1 if k == 3 else 0 for k in Do],
         'phi_9': [1 if k == 9 else 0 for k in Do], 'u0(odd ground state)': u0}
pp = W.prime_powers_upto(c)
for name, u in tests.items():
    u = [mp.mpf(x) for x in u]
    g = Jmap(u)
    lhs = mp.fsum(Qe[0, j] * g[j] for j in range(len(De))) + aa * mp.sqrt(2 * aa / 3) * mp.fsum(Qo[0, j] * u[j] for j in range(len(Do))) / mp.sqrt(2 * aa)
    mp.mp.dps = 60
    deg = max(k for k, x in zip(Do, u) if x != 0)
    pts = mp.linspace(0, 2 * aa, max(4, deg // 3 + 2))
    I = mp.quad(lambda r: ev(u, Do, r - aa) * Wf(r), pts)
    S = mp.fsum(mp.log(p) * W.chi4(n) / mp.sqrt(n) * ev(g, De, -aa + mp.log(n)) for n, p in pp)
    rhs = mp.sqrt(2 * aa) * (-I / 2 - S)
    mp.mp.prec = 400
    print(f"c={c} N={N} {name:22s}: form route={mp.nstr(lhs,20)}  kernel route={mp.nstr(rhs,20)}  rel.diff={mp.nstr(abs(lhs-rhs)/abs(lhs),3)}")
