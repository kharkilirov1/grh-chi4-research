import mpmath as mp
from check_qwen_prep import glmp, build_QA

def test_wglob(c_val, N_val, dps_val, NX, NU, xi_mode='full'):
    mp.mp.dps = dps_val
    Q_m, _, _, L_m = build_QA(c_val, N_val, dps_val)
    E_m = mp.eigsy(Q_m, eigvals_only=True)
    a_m = L_m / 2; T_m = mp.pi * c_val / 2
    tn = [mp.mpf(1)] + [mp.sqrt(2)] * N_val
    xs, xw = glmp(NX, mp.mpf(0), 2 * T_m)
    us, uw = glmp(NU, mp.mpf(0), a_m)

    chi = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)

    def Xi_full(x):
        s = mp.mpf('0.5') + 1j * x
        return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, [0, 1, 0, -1]))

    def Xi_afe(x):
        # Smooth approximate functional equation (Rubinstein/Lavrik style):
        # For odd chi4 (q=4), Lambda(s) = 2 * Re[ (4/pi)^{(s+1)/2} Gamma((s+1)/2) sum_{n>=1} chi4(n) n^{-s} * W(n^2 * pi / (4*...) ) ]
        # Wait: standard Riemann-Siegel main sum with hard cutoff N_rs = max(1, floor(sqrt(2*x/pi)))
        s = mp.mpf('0.5') + 1j * x
        N_rs = max(1, int(mp.floor(mp.sqrt(2 * abs(x) / mp.pi))))
        sm = mp.fsum(chi(n) * mp.power(n, -s) for n in range(1, N_rs + 1) if n % 2 == 1)
        return 2 * mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * sm)

    def Xi_afe_smooth(x):
        # Smooth cutoff using erfc((n - X_cut)/width) or Gaussian/erf on n / sqrt(2*x/pi)
        # Specifically: exact smoothed AFE for odd L(s, chi4) with Gaussian test exp(-pi * n^2 / (4 * X_eff))
        # Using X_eff = max(1, 2*|x|/pi), weight w(n) = 0.5 * erfc( (n - sqrt(2*x/pi)) / 0.5 ) for smooth transition,
        # OR standard Riemann-Siegel with 1st boundary term! Let's test hard AFE and smooth erfc AFE!
        s = mp.mpf('0.5') + 1j * x
        X0 = mp.sqrt(2 * abs(x) / mp.pi + 1)
        N_max = int(mp.ceil(X0 + 8))
        sm = mp.mpc(0)
        for n in range(1, N_max + 1, 2):
            w_n = mp.mpf('0.5') * mp.erfc((n - X0) / mp.mpf('0.8'))
            sm += chi(n) * w_n * mp.power(n, -s)
        return 2 * mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * sm)

    fn_xi = {'full': Xi_full, 'afe_hard': Xi_afe, 'afe_smooth': Xi_afe_smooth}[xi_mode]

    def psi(xi):
        return (xi/2)*mp.asin(xi/2) + mp.sqrt(1 - xi*xi/4) - 1

    alpha = mp.mpf('0.02'); beta = mp.mpf('0.7'); T23 = mp.power(T_m, mp.mpf(2)/3)
    F = []
    for x, w in zip(xs, xw):
        xi = x / T_m; s_sq = mp.sqrt(1 - xi*xi/4); z = (1 - xi*xi/4) * T23
        pref = mp.power((1 + s_sq)/2, -(a_m - mp.mpf('0.5')))
        bar = mp.power(z*z + beta*beta, -mp.mpf('0.125')) * mp.exp(-alpha / mp.power(z, mp.mpf('1.5')))
        F.append(w * fn_xi(x) * mp.exp(T_m * psi(xi)) * pref * bar)
    COSU = [[mp.cos(x * u) for x in xs] for u in us]
    wu = [mp.fsum(f * cs for f, cs in zip(F, row)) / mp.pi for row in COSU]
    cf = mp.matrix([2 * mp.fsum(uw[j] * wu[j] * tn[n] * ((-1)**n) * mp.cos(2*mp.pi*n*us[j]/L_m) / mp.sqrt(L_m) for j in range(NU)) for n in range(N_val+1)])
    nr = (cf.T * cf)[0]; e_val = (cf.T * Q_m * cf)[0] / nr
    print(f"  c={c_val:2d} [{xi_mode:10s}]: E={mp.nstr(e_val, 6)}, lam0={mp.nstr(E_m[0], 6)}, E/lam0={mp.nstr(e_val/E_m[0], 6)}, E/lam1={mp.nstr(e_val/E_m[1], 4)}", flush=True)

print("=== TEST 1: L-free AFE sum in w_glob ===", flush=True)
test_wglob(14, 80, 50, 140, 200, 'afe_hard')
test_wglob(14, 80, 50, 140, 200, 'afe_smooth')
test_wglob(28, 140, 65, 220, 300, 'afe_smooth')

print("\n=== TEST 2: w_glob [full] at c=42 ===", flush=True)
test_wglob(42, 170, 85, 240, 340, 'full')
