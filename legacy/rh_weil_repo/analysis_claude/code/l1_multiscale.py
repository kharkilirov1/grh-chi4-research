"""Rigorous (GRH) zeros-only lower bound for Gamma via multiscale Euler-Lagrange.
For the minimiser u (eigenvalue mu) and band edges Y_0<...<Y_K:  s_k := sqrt(E_{<=Y_k}/mu),
   s_k <= tau_k * s_{k+1} + eps_k + M_k*sqrt(mu/2),   s_K <= 1,
tau_k = ||S_(Y_k,Y_k+1] I_k||, eps_k = ||S_(>Y_k+1) I_k||, I_k = windowed interpolation on zeros <= Y_k
(odd problem: sin kernels; e0-perp problem: cos kernels + extra node 0 with H(0)=0).
Then Gamma^2 >= 1 / ( s_0^2/gamma_1^2 + 1/Y_0^2 ).  Zeros above 320 enter eps only through a tail bound."""
import sys, json
import mpmath as mp
mp.mp.dps = 30
c = int(sys.argv[1]); kind = sys.argv[2]  # 'odd' or 'perp'
th = [mp.mpf(x) for x in sys.argv[3].split(',')]
a = mp.log(c) / 2; T = mp.pi * c / 2
Z = [mp.mpf(z) for z in json.load(open('zeros_chi4_320.json'))]
def F(p, z):
    if z == 0:
        return mp.sqrt(mp.pi) * mp.gamma(p + 1) / mp.gamma(p + mp.mpf(3) / 2)
    z = abs(z)
    return mp.sqrt(mp.pi) * mp.gamma(p + 1) * (2 / z) ** (p + mp.mpf(1) / 2) * mp.besselj(p + mp.mpf(1) / 2, z)
sg = -1 if kind == 'odd' else 1
K = lambda p, g, h: a / 2 * (F(p, a * (g - h)) + sg * F(p, a * (g + h)))
def consts(p, Y0, Y1):
    L = [g for g in Z if g <= Y0]
    nodes = L + ([mp.mpf(0)] if kind == 'perp' else [])
    B = mp.matrix([[K(p, gi, gj) for gj in nodes] for gi in nodes]); Bi = B ** -1
    cols = list(range(len(L)))  # data columns (node 0 carries data 0)
    def opn(rows, tail=False):
        if not rows:
            return mp.mpf(0)
        Mx = mp.matrix([[K(p, g, gj) for gj in nodes] for g in rows]) * Bi
        Mx = mp.matrix([[Mx[i, j] for j in cols] for i in range(Mx.rows)])
        return mp.sqrt(max(mp.eigsy(Mx.T * Mx)[0]))
    Bf = [g for g in Z if Y0 < g <= Y1]; Hh = [g for g in Z if g > Y1]
    tau, eps = opn(Bf), opn(Hh)
    # tail beyond 320: |K(p,g,gj)| <= a*sqrt(pi)Gamma(p+1)2^(p+1/2)*sqrt(2/pi)/(a(g-gj))^(p+1); density <= log(g)/2pi+1
    colsum = mp.fsum(abs(Bi[i, j]) for i in range(Bi.rows) for j in cols)
    Ct = a * mp.sqrt(mp.pi) * mp.gamma(p + 1) * 2 ** (p + mp.mpf(1) / 2) * mp.sqrt(2 / mp.pi) / a ** (p + 1)
    tail2 = mp.quad(lambda g: (mp.log(g) / (2 * mp.pi) + 1) * (Ct * colsum / (g - Y0) ** (p + 1)) ** 2, [Z[-1], mp.inf])
    return tau, mp.sqrt(eps ** 2 + tail2), len(L)
print(f"c={c} kind={kind} T_c={mp.nstr(T,5)} bands (in T_c): {[float(t) for t in th]}")
Ys = [t * T for t in th]
S = {len(Ys) - 1: mp.mpf(1)}
for k in range(len(Ys) - 2, -1, -1):
    best = None
    for p in (1, 2, 3):
        tau, eps, nl = consts(p, Ys[k], Ys[k + 1])
        val = tau * S[k + 1] + eps
        if best is None or val < best[0]:
            best = (val, p, tau, eps, nl)
    S[k] = min(mp.mpf(1), best[0])
    print(f"  band {mp.nstr(Ys[k]/T,3)}T..{mp.nstr(Ys[k+1]/T,3)}T: p={best[1]} #low={best[4]} tau={mp.nstr(best[2],4)} eps={mp.nstr(best[3],4)}  s<={mp.nstr(S[k],4)}", flush=True)
g1 = Z[0]
# Abel summation:  sum_gamma |U|^2/gamma^2 / mu <= s_0^2(1/g1^2-1/Y0^2) + sum_k s_k^2 (1/Y_{k-1}^2 - 1/Y_k^2) + 1/Y_K^2
W = S[0] ** 2 * (1 / g1 ** 2 - 1 / Ys[0] ** 2) + mp.fsum(S[k] ** 2 * (1 / Ys[k - 1] ** 2 - 1 / Ys[k] ** 2) for k in range(1, len(Ys))) + 1 / Ys[-1] ** 2
Gam = 1 / mp.sqrt(W)
print(f"  RESULT c={c} {kind}: Gamma >= {mp.nstr(Gam,5)} = {mp.nstr(Gam/T,4)} T_c   (zeros only; GRH)")
