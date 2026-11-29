import math
import mpmath


def assemble(lam2, band_z, dps=40):
    mpmath.mp.dps = dps
    mpf = mpmath.mpf
    L = mpmath.log(lam2)
    BND = (mpmath.euler + mpmath.log(4 * mpmath.pi)
           - mpmath.log((mpmath.e**L + 1) / (mpmath.e**L - 1))) / 2

    Mx = int(math.floor(lam2 + 1e-9))
    sv = [True] * (Mx + 1)
    sv[0] = sv[1] = False
    for p in range(2, int(Mx**0.5) + 1):
        if sv[p]:
            for q in range(p * p, Mx + 1, p):
                sv[q] = False
    KP, W = [], []
    for p in range(2, Mx + 1):
        if sv[p]:
            lp = mpmath.log(p)
            pk = p
            while pk <= Mx:
                KP.append(pk)
                W.append(lp / mpmath.sqrt(mpf(pk)))
                pk *= p
    Tn = [mpmath.log(mpf(k)) for k in KP]

    N = int(band_z * float(L) / (2 * math.pi)) + 5
    w = 2 * mpmath.pi / L
    GR = lambda y: mpmath.e**(y / 2) / (mpmath.e**y - mpmath.e**(-y))
    G0 = lambda y: mpmath.e**(y / 2) + mpmath.e**(-y / 2)

    Ps = []; Pc = []; Pcy = []; As = []; Ac = []; Acy = []; pS = []; pC = []; pY = []
    for k in range(N + 1):
        a = w * k
        Ps.append(mpmath.quad(lambda y: mpmath.sin(a * y) * G0(y), [0, L]))
        Pc.append(mpmath.quad(lambda y: mpmath.cos(a * y) * G0(y), [0, L]))
        Pcy.append(mpmath.quad(lambda y: y * mpmath.cos(a * y) * G0(y), [0, L]))
        As.append(mpmath.quad(lambda y: mpmath.sin(a * y) * GR(y), [0, L]))
        Ac.append(mpmath.quad(lambda y: (mpmath.cos(a * y) - 1) * GR(y), [0, L]))
        Acy.append(mpmath.quad(lambda y: y * mpmath.cos(a * y) * GR(y), [0, L]))
        pS.append(sum(W[j] * mpmath.sin(a * Tn[j]) for j in range(len(KP))))
        pC.append(sum(W[j] * mpmath.cos(a * Tn[j]) for j in range(len(KP))))
        pY.append(sum(W[j] * Tn[j] * mpmath.cos(a * Tn[j]) for j in range(len(KP))))

    sgn = lambda k: (k > 0) - (k < 0)

    def Qe(n, m):
        if n == m:
            an = abs(n)
            pole = 2 * Pc[an] - (2 / L) * Pcy[an]
            arch = 2 * (Ac[an] + BND) - (2 / L) * Acy[an]
            prime = 2 * pC[an] - (2 / L) * pY[an]
            return pole - arch - prime
        d = mpmath.pi * (n - m)
        pole = (sgn(m) * Ps[abs(m)] - sgn(n) * Ps[abs(n)]) / d
        arch = (sgn(m) * As[abs(m)] - sgn(n) * As[abs(n)]) / d
        prime = (sgn(m) * pS[abs(m)] - sgn(n) * pS[abs(n)]) / d
        return pole - arch - prime

    NS = list(range(-N, N + 1))
    K = len(NS)
    Q = mpmath.matrix(K, K)
    for i in range(K):
        for j in range(i, K):
            v = Qe(NS[i], NS[j])
            Q[i, j] = v
            Q[j, i] = v

    P = mpmath.matrix(K, N + 1)
    i0 = NS.index(0)
    P[i0, 0] = mpf(1)
    for q in range(1, N + 1):
        P[NS.index(q), q] = 1 / mpmath.sqrt(2)
        P[NS.index(-q), q] = 1 / mpmath.sqrt(2)
    Qev = P.T * Q * P

    E, V = mpmath.eigsy(Qev)
    idx = min(range(Qev.rows), key=lambda t: E[t])
    xi = P * V[:, idx]
    return {
        "xi": [xi[t] for t in range(K)],
        "poles": [w * NS[t] for t in range(K)],
        "eps0": E[idx],
        "n_primes": len(KP),
        "N": N,
        "band": float(2 * math.pi * N / float(L)),
        "Qev": Qev,
        "L": L,
        "w": w,
        "NS": NS,
    }


def extract_zeros(xi, poles, scan_z, step="0.04", iters=120):
    g = lambda z: sum(xi[t] / (z - poles[t]) for t in range(len(xi)))
    P = sorted(poles)
    st = mpmath.mpf(step)
    n = int((scan_z - 0.5) / float(st))
    zs = [mpmath.mpf("0.5") + i * st for i in range(n)]
    gv = [g(z) for z in zs]
    out = []
    for i in range(len(zs) - 1):
        if gv[i] * gv[i + 1] < 0 and not any(zs[i] < p < zs[i + 1] for p in P):
            a, b = zs[i], zs[i + 1]
            for _ in range(iters):
                mm = (a + b) / 2
                fm = g(mm)
                if gv[i] * fm <= 0:
                    b = mm
                else:
                    a = mm
            out.append((a + b) / 2)
    return sorted(out)


if __name__ == "__main__":
    LAM2, BAND, DPS = 13, 70, 40
    print(f"CCM localized Weil form, TRIG basis | lam^2={LAM2}, dps={DPS}")
    d = assemble(LAM2, BAND, DPS)
    print(f"  primes used = {d['n_primes']}   N = {d['N']}   band = {d['band']:.1f}"
          f"   eps0 = {mpmath.nstr(d['eps0'], 8)}")
    zer = extract_zeros(d["xi"], d["poles"], BAND - 5)
    gam = [mpmath.zetazero(k).imag for k in range(1, 9)]
    print("  zeros of g(z) (extracted WITHOUT knowledge of gamma) vs Riemann zeros:")
    for k, gk in enumerate(gam):
        z0 = min(zer, key=lambda z: abs(z - gk))
        print(f"    gamma_{k+1}: {mpmath.nstr(gk,10)}   error = {mpmath.nstr(abs(z0-gk),4)}")
