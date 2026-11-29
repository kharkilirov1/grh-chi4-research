import mpmath as mp
from check_qwen_kappa import build_M

s_grid = ['0.32', '0.16', '0.08', '0.04', '0.02', '0.01', '0.005', '0.002']

for c, N_list, dps in [(28, [120, 160], 65), (42, [160, 200], 85)]:
    for N in N_list:
        M, L_mp = build_M(c, N, dps)
        E, V = mp.eigsy(M)
        a = L_mp / 2
        c_vec = [V[0, 0]] + [mp.sqrt(2) * V[n, 0] for n in range(1, N + 1)]
        u0 = sum(((-1)**n) * c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
        if u0 < 0:
            c_vec = [-x for x in c_vec]
        print(f"\n=== c={c} N={N} (a={float(a):.4f}, lam0={mp.nstr(E[0], 5)}) ===", flush=True)
        print(f"  {'s=a-t':>7} | {'t/a':>6} | {'u0(t)':>11} | {'kappa':>10} | {'G_a(s)':>10}", flush=True)
        for s_str in s_grid:
            s = mp.mpf(s_str)
            t = a - s
            u = sum(((-1)**n) * c_vec[n] * mp.cos(n * mp.pi * t / a) for n in range(N + 1)) / mp.sqrt(L_mp)
            du = sum(((-1)**n) * c_vec[n] * (-n * mp.pi / a) * mp.sin(n * mp.pi * t / a) for n in range(1, N + 1)) / mp.sqrt(L_mp)
            kap = -du / u
            G_s = (kap + mp.pi) * mp.exp(-2 * t)
            print(f"  {s_str:>7} | {float(t/a):6.4f} | {float(u):11.4e} | {float(kap):10.4f} | {float(G_s):10.5f}", flush=True)
