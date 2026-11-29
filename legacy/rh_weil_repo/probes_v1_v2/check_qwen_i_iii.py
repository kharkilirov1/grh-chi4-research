import math
import mpmath as mp

def build_M(c, N, dps, filter_fn=lambda p: True):
    mp.mp.dps = dps
    q = 4; L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    chi = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)
    isprime = [True] * (int(c) + 1); isprime[:2] = [False, False]
    pr = []
    for p in range(2, int(c) + 1):
        if isprime[p]:
            for x in range(p * p, int(c) + 1, p): isprime[x] = False
            if filter_fn(p):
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

print("=== TEST (i): Prime subsets at c=14 (N=60, dps=40) ===", flush=True)
for label, fn in [
    ("ALL (p<=14)", lambda p: True),
    ("p <= sqrt(14)", lambda p: p <= 3),
    ("p == 1 mod 4", lambda p: p % 4 == 1),
    ("p == 3 mod 4", lambda p: p % 4 == 3),
    ("ALL except p=3", lambda p: p != 3),
]:
    M, _ = build_M(14, 60, 40, fn)
    ev = mp.eigsy(M, eigvals_only=True)
    print(f"  [{label:16s}]: lambda0_even = {mp.nstr(ev[0], 5)}, lambda1_even = {mp.nstr(ev[1], 5)}", flush=True)

print("\n=== TEST (ii): Smoothness across p=13 (N=65, dps=45) ===", flush=True)
for c_val in [12.6, 12.8, 12.95, 13.05, 13.2, 13.4]:
    M, _ = build_M(c_val, 65, 45)
    ev = mp.eigsy(M, eigvals_only=True)
    print(f"  c={c_val:5.2f}: lambda0_even = {mp.nstr(ev[0], 8)}, ln(lam0) = {float(mp.log(ev[0])):.6f}", flush=True)

print("\n=== TEST (iii): Width w(c) and u0(a)/u0(0) at c=14, 28, 42 ===", flush=True)
for c, N, dps in [(14, 70, 45), (28, 120, 60), (42, 160, 80)]:
    M, L_mp = build_M(c, N, dps)
    E, V = mp.eigsy(M)
    L = float(L_mp); a = L / 2
    c_vec = [V[0, 0]] + [mp.sqrt(2) * V[n, 0] for n in range(1, N + 1)]
    u_center = sum(((-1)**n) * c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
    u_edge   = sum(c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
    M_pts = 400
    dt = a / M_pts
    c_fl = [float(x) for x in c_vec]
    norm2 = 0.0; t2_sum = 0.0
    for j in range(M_pts):
        t = (j + 0.5) * dt
        val = sum(((-1)**n) * c_fl[n] * math.cos(n * math.pi * t / a) for n in range(N + 1)) / math.sqrt(L)
        norm2 += 2.0 * dt * (val * val)
        t2_sum += 2.0 * dt * (t * t) * (val * val)
    w_rms = math.sqrt(t2_sum / norm2)
    print(f"  c={c:2d} (a={a:.3f}): u0(0)={float(abs(u_center)):.5f}, u0(a)={float(abs(u_edge)):.3e}, u0(a)/u0(0)={float(abs(u_edge/u_center)):.3e}, w_rms={w_rms:.4f} (w_rms/a={w_rms/a:.4f})", flush=True)
