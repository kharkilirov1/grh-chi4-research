import mpmath as mp

def build_full(c, N, dps, mode='chi4'):
    mp.mp.dps = dps
    q = 4; L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    sqrt5 = mp.sqrt(5)
    kappa = (mp.sqrt(10 - 2 * sqrt5) - 2) / (sqrt5 - 1)
    per = [mp.mpf(0), mp.mpf(1), -kappa, kappa, mp.mpf(-1)]
    chi4 = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)

    isprime = [True] * (int(c) + 1); isprime[:2] = [False, False]
    pr = []; theta_gt2 = mp.mpf(0)
    for p in range(2, int(c) + 1):
        if isprime[p]:
            for x in range(p * p, int(c) + 1, p): isprime[x] = False
            if p > 2 or mode == 'DH':
                theta_gt2 += mp.log(p)
            x = p; k = 1
            while x <= c:
                val = (chi4(p)**k) if mode == 'chi4' else per[x % 5]
                if val != 0:
                    pr.append((mp.log(x), val * mp.log(p) / mp.power(x, sig)))
                x *= p; k += 1

    def tail(b):
        s1 = mp.mpc(0); s2 = mp.mpc(0); r = mp.exp(-2*L); scale = mp.exp(-2*alpha*L)
        for k in range(10000):
            d = 2*(alpha + k) - 1j*b; e = scale * r**k
            t1 = e/d; t2 = e*(L/d + 1/d**2); s1 += t1; s2 += t2
            if abs(t1) < mp.power(10, -dps-10): break
        return s1, s2

    t0 = mp.re(tail(0)[0]); const = mp.digamma(alpha) + mp.log(q/mp.pi) + 2*t0
    As, Ac, Acy, pS, pC, pY = [], [], [], [], [], []
    for n in range(N + 1):
        b = w*n; t1, t2 = tail(b); zz = alpha + 1j*b/2
        As.append(mp.im(mp.digamma(zz))/2 - mp.im(t1))
        Ac.append(-(mp.re(mp.digamma(zz)) - mp.digamma(alpha))/2 - (mp.re(t1) - t0))
        Acy.append(mp.re(mp.polygamma(1, zz))/4 - mp.re(t2))
        pS.append(sum(W*mp.sin(b*y) for y, W in pr))
        pC.append(sum(W*mp.cos(b*y) for y, W in pr))
        pY.append(sum(W*y*mp.cos(b*y) for y, W in pr))

    sg = lambda n: (n > 0) - (n < 0)
    def Q_el(n, m, with_p=True):
        if n == m:
            k = abs(n); val = -2*Ac[k] + const + 2*Acy[k]/L
            if with_p: val += -2*pC[k] + 2*pY[k]/L
            return val
        pm = pS[abs(m)] if with_p else 0; pn = pS[abs(n)] if with_p else 0
        return -(sg(m)*(As[abs(m)]+pm) - sg(n)*(As[abs(n)]+pn))/(mp.pi*(n-m))

    Q_ev = mp.matrix(N+1); A_ev = mp.matrix(N+1)
    Q_ev[0,0] = Q_el(0,0,True); A_ev[0,0] = Q_el(0,0,False) + theta_gt2
    for m in range(1, N+1):
        Q_ev[0,m] = Q_ev[m,0] = mp.sqrt(2)*Q_el(0,m,True)
        A_ev[0,m] = A_ev[m,0] = mp.sqrt(2)*Q_el(0,m,False)
    for n in range(1, N+1):
        for m in range(n, N+1):
            Q_ev[n,m] = Q_ev[m,n] = Q_el(n,m,True) + Q_el(n,-m,True)
            A_ev[n,m] = A_ev[m,n] = Q_el(n,m,False) + Q_el(n,-m,False) + (theta_gt2 if n==m else 0)

    Q_od = mp.matrix(N); A_od = mp.matrix(N)
    for n in range(1, N+1):
        for m in range(n, N+1):
            Q_od[n-1,m-1] = Q_od[m-1,n-1] = Q_el(n,m,True) - Q_el(n,-m,True)
            A_od[n-1,m-1] = A_od[m-1,n-1] = Q_el(n,m,False) - Q_el(n,-m,False) + (theta_gt2 if n==m else 0)
    return Q_ev, A_ev, Q_od, A_od, L

def spec_d(Q, A):
    ea, Va = mp.eigsy(A)
    Ah = Va * mp.diag([1 / mp.sqrt(x) for x in ea]) * Va.T
    return mp.eigsy(Ah * Q * Ah, eigvals_only=True)

print("=== 1. EXACT WEINSTEIN-KREIN RESIDUES R0, R1 FOR chi4 ===", flush=True)
for c, N, dps in [(14, 80, 50), (28, 140, 65), (33, 150, 70)]:
    Q_ev, A_ev, Q_od, A_od, L = build_full(c, N, dps, 'chi4')
    E_ev, V_ev = mp.eigsy(Q_ev)
    E_od = mp.eigsy(Q_od, eigvals_only=True)
    # R_n = <e0, u_n> * u_n(a), where e0 = phi_0 -> <e0, u_n> = V_ev[0, n], u_n(a) = (V_ev[0,n] + sqrt(2)*sum_{k>=1} V_ev[k,n])/sqrt(L)
    R = []
    for n in range(N + 1):
        e0_un = V_ev[0, n]
        un_a = (V_ev[0, n] + mp.sqrt(2) * mp.fsum(V_ev[k, n] for k in range(1, N + 1))) / mp.sqrt(L)
        R.append(e0_un * un_a)
    S_ge1 = mp.fsum(R[n] / (E_ev[n] - E_od[0]) for n in range(1, N + 1))
    wk_gap = R[0] / S_ge1
    true_gap = E_od[0] - E_ev[0]
    print(f"c={c:2d} (N={N}): lam0_ev={mp.nstr(E_ev[0], 5)}, lam0_od={mp.nstr(E_od[0], 5)} | R0={mp.nstr(R[0], 5)}, R1={mp.nstr(R[1], 5)}, S_ge1={mp.nstr(S_ge1, 5)} | gap={mp.nstr(true_gap, 5)} vs R0/S_ge1={mp.nstr(wk_gap, 5)}", flush=True)

print("\n=== 2. DH DISCRIMINATOR (d_k = 1 - s_k^2 and R0) across c* = 30.82..31.24 ===", flush=True)
for c in [30.0, 30.5, 30.82, 31.24, 33.0]:
    N = 100; dps = 45
    Q_ev, A_ev, Q_od, A_od, L = build_full(c, N, dps, 'DH')
    E_ev, V_ev = mp.eigsy(Q_ev)
    E_od = mp.eigsy(Q_od, eigvals_only=True)
    d_ev = spec_d(Q_ev, A_ev)
    d_od = spec_d(Q_od, A_od)
    un0_a = (V_ev[0, 0] + mp.sqrt(2) * mp.fsum(V_ev[k, 0] for k in range(1, N + 1))) / mp.sqrt(L)
    R0 = V_ev[0, 0] * un0_a
    print(f"DH c={c:5.2f}: l0_ev={float(E_ev[0]):+.4e}, l0_od={float(E_od[0]):+.4e} | d_ev[:2]=[{float(d_ev[0]):+.4e}, {float(d_ev[1]):+.4e}] | d_od[:2]=[{float(d_od[0]):+.4e}, {float(d_od[1]):+.4e}] | R0={float(R0):+.4e}", flush=True)
