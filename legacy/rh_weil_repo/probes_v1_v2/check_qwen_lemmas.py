"""Verify Qwen's Lemma 2 sum rule, (I1a) theta', (I3a, I3b), and criterion (S) for chi4 vs DH."""
import mpmath as mp, time
from math import isqrt

def build_full_clean(c_val, N, dps=55, mode='chi4'):
    mp.mp.dps = dps
    L = mp.log(c_val); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    sqrt5 = mp.sqrt(5)
    kappa = (mp.sqrt(10 - 2 * sqrt5) - 2) / (sqrt5 - 1)
    per = [mp.mpf(0), mp.mpf(1), -kappa, kappa, mp.mpf(-1)]
    chi4 = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)

    isprime = [True] * (int(c_val) + 1); isprime[:2] = [False, False]
    pr = []
    for p in range(2, int(c_val) + 1):
        if isprime[p]:
            for x in range(p * p, int(c_val) + 1, p): isprime[x] = False
            x = p; k = 1
            while x <= c_val:
                val = (chi4(p) ** k) if mode == 'chi4' else per[x % 5]
                if val != 0:
                    pr.append((mp.log(x), val * mp.log(p) / mp.power(x, sig)))
                x *= p; k += 1

    def tail(b):
        s1 = mp.mpc(0); s2 = mp.mpc(0); r = mp.exp(-2 * L); scale = mp.exp(-2 * alpha * L)
        for k in range(10000):
            d = 2 * (alpha + k) - 1j * b; e = scale * (r ** k)
            t1 = e / d; t2 = e * (L / d + 1 / (d * d)); s1 += t1; s2 += t2
            if abs(t1) < mp.power(10, -dps - 10): break
        return s1, s2

    t0 = mp.re(tail(0)[0]); const = mp.digamma(alpha) + mp.log(4 / mp.pi) + 2 * t0
    As, Ac, Acy, pS, pC, pY = [], [], [], [], [], []
    for n in range(N + 1):
        b = w * n; t1, t2 = tail(b); zz = alpha + 1j * b / 2
        As.append(mp.im(mp.digamma(zz)) / 2 - mp.im(t1))
        Ac.append(-(mp.re(mp.digamma(zz)) - mp.digamma(alpha)) / 2 - (mp.re(t1) - t0))
        Acy.append(mp.re(mp.polygamma(1, zz)) / 4 - mp.re(t2))
        pS.append(sum(W * mp.sin(b * y) for y, W in pr))
        pC.append(sum(W * mp.cos(b * y) for y, W in pr))
        pY.append(sum(W * y * mp.cos(b * y) for y, W in pr))

    sg = lambda n: (n > 0) - (n < 0)
    def Q_el(n, m):
        if n == m:
            k = abs(n)
            return -2 * Ac[k] + const + 2 * Acy[k] / L - 2 * pC[k] + 2 * pY[k] / L
        return -(sg(m) * (As[abs(m)] + pS[abs(m)]) - sg(n) * (As[abs(n)] + pS[abs(n)])) / (mp.pi * (n - m))

    Q_ev = mp.matrix(N + 1); Q_od = mp.matrix(N)
    sqrt2 = mp.sqrt(2)
    Q_ev[0, 0] = Q_el(0, 0)
    for m in range(1, N + 1):
        Q_ev[0, m] = Q_ev[m, 0] = sqrt2 * Q_el(0, m)
    for n in range(1, N + 1):
        for m in range(n, N + 1):
            Q_ev[n, m] = Q_ev[m, n] = Q_el(n, m) + Q_el(n, -m)
            Q_od[n - 1, m - 1] = Q_od[m - 1, n - 1] = Q_el(n, m) - Q_el(n, -m)
    return Q_ev, Q_od, L

print("=== 1. chi4: Sum rule, (I1a) theta', (I3a, I3b) ===", flush=True)
for c_val, N, dps in [(14, 80, 50), (28, 120, 60)]:
    Qe, Qo, L = build_full_clean(c_val, N, dps, 'chi4')
    Ee, Ve = mp.eigsy(Qe)
    Eo = mp.eigsy(Qo, eigvals_only=True)
    sqrt2 = mp.sqrt(2)
    va = []; R = []
    for n in range(N + 1):
        vna = (Ve[0, n] + sqrt2 * mp.fsum(Ve[k, n] for k in range(1, N + 1))) / mp.sqrt(L)
        va.append(abs(vna))
        R.append(Ve[0, n] * vna)
    sum_R = mp.fsum(R)
    e0_a = 1 / mp.sqrt(L)
    d = Ee[1] - Ee[0]
    theta_prime = (d * d / R[1]) * mp.fsum(abs(R[n]) / ((Ee[n] - Ee[1]) ** 2) for n in range(2, N + 1))
    T_c = mp.pi * c_val / 2
    I3a = (va[1] / va[0]) / (T_c ** 2)
    I3b = (Ee[1] / Ee[0]) / ((va[1] / va[0]) ** 2)
    # Check (S) at z = -10, -1, 0, lam0_e - 1e-10 (or sign of R0)
    sup_S = max(mp.fsum(abs(R[n]) / (Ee[n] - z) for n in range(1, N + 1)) / (R[0] / (Ee[0] - z))
                for z in [mp.mpf(-100), mp.mpf(-10), mp.mpf(-1), mp.mpf(0), Ee[0] * mp.mpf('0.5')])
    print(f"c={c_val}: sum_R={mp.nstr(sum_R, 6)} vs e0(a)={mp.nstr(e0_a, 6)} | theta'={mp.nstr(theta_prime, 4)} | I3a={mp.nstr(I3a, 5)} | I3b={mp.nstr(I3b, 5)} | sup_S={mp.nstr(sup_S, 4)}", flush=True)

print("\n=== 2. DH across 30.82: Criterion (S) and R0 sign ===", flush=True)
for c_val in [30.0, 30.5, 30.82, 31.24]:
    Qe, Qo, L = build_full_clean(c_val, 90, 45, 'DH')
    Ee, Ve = mp.eigsy(Qe)
    Eo = mp.eigsy(Qo, eigvals_only=True)
    sqrt2 = mp.sqrt(2)
    R = [Ve[0, n] * (Ve[0, n] + sqrt2 * mp.fsum(Ve[k, n] for k in range(1, 91))) / mp.sqrt(L) for n in range(91)]
    print(f"DH c={c_val:5.2f}: l0_ev={float(Ee[0]):+.4e}, l0_od={float(Eo[0]):+.4e} | R0={float(R[0]):+.4e}, R1={float(R[1]):+.4e}", flush=True)
