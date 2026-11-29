import mpmath as mp

def build_M(c, N, dps):
    mp.mp.dps = dps
    q = 4; L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    chi = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)
    isprime = [True] * (int(c) + 1); isprime[:2] = [False, False]
    pr = []
    for p in range(2, int(c) + 1):
        if isprime[p]:
            for x in range(p * p, int(c) + 1, p): isprime[x] = False
            x = p; k = 1
            while x <= c:
                if chi(p): pr.append((mp.log(x), chi(p)**k * mp.log(p) / mp.power(x, sig)))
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
    def Q(n, m):
        if n == m:
            k = abs(n); return -2*Ac[k] + const + 2*Acy[k]/L - 2*pC[k] + 2*pY[k]/L
        return -(sg(m)*(As[abs(m)]+pS[abs(m)]) - sg(n)*(As[abs(n)]+pS[abs(n)]))/(mp.pi*(n-m))
    M = mp.matrix(N+1); M[0,0] = Q(0,0)
    for m in range(1, N+1): M[0,m] = M[m,0] = mp.sqrt(2)*Q(0,m)
    for n in range(1, N+1):
        for m in range(n, N+1): M[n,m] = M[m,n] = Q(n,m) + Q(n,-m)
    return M, L

s_vals = [0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8]

for c, N, dps in [(28, 160, 65), (42, 200, 85)]:
    M, L_mp = build_M(c, N, dps)
    E, V = mp.eigsy(M)
    a = L_mp / 2
    c_vec = [V[0, 0]] + [mp.sqrt(2) * V[n, 0] for n in range(1, N + 1)]
    u0_0 = sum(((-1)**n) * c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
    if u0_0 < 0:
        c_vec = [-x for x in c_vec]
        u0_0 = -u0_0
    u0_a = sum(c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
    tot_S = mp.log(u0_0 / abs(u0_a))
    int_G_from_S = (tot_S + mp.pi * a) / c + mp.mpf(1) / c

    print(f"\n=== c={c} N={N} (a={float(a):.4f}) | S={float(tot_S):.4f} | int_G(from S)={float(int_G_from_S):.5f} ===", flush=True)
    print(f"  {'s':>6} | {'G=(kap+pi)/c':>12} | {'2/sqrt(e^4s-1)':>14} | {'G*sqrt(s)':>9} | {'H(s)':>8} | {'sin(H)':>8} | {'e^-2s':>8} | {'sinH/e^-2s':>10}", flush=True)
    for s_f in s_vals:
        s = mp.mpf(str(s_f))
        if s >= a:
            continue
        t = a - s
        u = sum(((-1)**n) * c_vec[n] * mp.cos(n * mp.pi * t / a) for n in range(N + 1)) / mp.sqrt(L_mp)
        du = sum(((-1)**n) * c_vec[n] * (-n * mp.pi / a) * mp.sin(n * mp.pi * t / a) for n in range(1, N + 1)) / mp.sqrt(L_mp)
        kap = -du / u
        G_q = (kap + mp.pi) / c
        G_mod = 2 / mp.sqrt(mp.exp(4 * s) - 1)
        H_s = (mp.log(u0_0 / u) + mp.pi * (a - s)) / c + mp.mpf(1) / c
        sin_H = mp.sin(H_s)
        e2s = mp.exp(-2 * s)
        print(f"  {s_f:6.3f} | {float(G_q):12.5f} | {float(G_mod):14.5f} | {float(G_q*mp.sqrt(s)):9.4f} | {float(H_s):8.5f} | {float(sin_H):8.5f} | {float(e2s):8.5f} | {float(sin_H/e2s):10.5f}", flush=True)
