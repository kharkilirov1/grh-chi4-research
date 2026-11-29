"""Fast verification of Qwen's (I1)-(I3) in the exact unshifted [-a, a] basis of check_argon_and_dh.py."""
import mpmath as mp, time
from math import isqrt

def chi4(n): return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def build_Qe_Qo_unshifted(c_val, N, dps=60):
    mp.mp.dps = dps
    c = mp.mpf(c_val)
    L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    primes = [p for p in range(2, int(c_val) + 1) if all(p % d for d in range(2, isqrt(p) + 1))]
    pr = []
    for p in primes:
        x = p; k = 1
        while x <= c_val:
            val = chi4(p) ** k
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

for c_val, N, dps in [(14, 80, 50), (28, 120, 60)]:
    t0 = time.time()
    Qe, Qo, L = build_Qe_Qo_unshifted(c_val, N, dps)
    Ee, Ve = mp.eigsy(Qe)
    Eo = mp.eigsy(Qo, eigvals_only=True)
    sqrt2 = mp.sqrt(2)
    # Fix sign of each eigenvector so v_n(a) > 0, then R_n = <e0, v_n> * v_n(a)
    R = []; va = []; e0v = []
    for n in range(N + 1):
        vna = (Ve[0, n] + sqrt2 * mp.fsum(Ve[k, n] for k in range(1, N + 1))) / mp.sqrt(L)
        sgn = 1 if vna >= 0 else -1
        va.append(sgn * vna)
        e0v.append(sgn * Ve[0, n])
        R.append(Ve[0, n] * vna)
    neg_R = sum(1 for r in R if r <= 0)
    term1 = R[1] / (Ee[1] - Eo[0])
    tail_sum = mp.fsum(abs(R[n]) / (Ee[n] - Eo[0]) for n in range(2, N + 1))
    theta = tail_sum / term1
    I2 = e0v[0] / e0v[1]
    T_c = mp.pi * c_val / 2
    I3_over_Tc2 = (va[0] / va[1]) * (Ee[1] / Ee[0]) / (T_c ** 2)
    print(f"c={c_val} (N={N}, {time.time()-t0:.1f}s): neg_R={neg_R}/{N+1} | theta={mp.nstr(theta, 4)} | I2={mp.nstr(I2, 5)} | I3/Tc^2={mp.nstr(I3_over_Tc2, 5)} | min_R={mp.nstr(min(R), 3)}", flush=True)
