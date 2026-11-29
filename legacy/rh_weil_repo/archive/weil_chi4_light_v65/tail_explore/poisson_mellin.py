import math
import mpmath as mp

mp.mp.dps = 18

def chi4(n):
    n = int(n)
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1

def theta_symbol(xi):
    xi = mp.mpf(xi)
    z1 = mp.mpf("0.75") + 0.5j * xi
    z2 = mp.mpf("0.75") - 0.5j * xi
    return (mp.mpf(4) / mp.pi) ** (1j * xi) * mp.gamma(z1) / mp.gamma(z2)

def a_arch_symbol(xi):
    xi = mp.mpf(xi)
    return mp.log(mp.mpf(4) / mp.pi) + mp.re(mp.psi(0, mp.mpf("0.75") + 0.5j * xi))

def simpson_nodes(a, b, N):
    h = (b - a) / N
    xs = [a + k * h for k in range(N + 1)]
    ws = [h / 3.0 * (1 if k in (0, N) else (4 if k % 2 == 1 else 2)) for k in range(N + 1)]
    return xs, ws

def test_1_poisson_mod4():
    print("=== Test 1: Coordinates x = e^t and Poisson summation mod 4 (analytic & bump) ===")
    for c in [14.0, 28.0, 61.0]:
        a = 0.5 * math.log(c)
        xmin, xmax = c**(-0.5), c**0.5
        # Smooth C^2-ish or smooth bump supported inside (-a, a)
        def f(t):
            if abs(t) >= a * 0.90:
                return 0.0
            u = t / (a * 0.90)
            return math.exp(-1.0 / (1.0 - u * u)) * (1.0 + 0.3 * math.sin(2.0 * t))

        def phi(x):
            if x <= xmin or x >= xmax:
                return 0.0
            return (x ** -0.5) * f(math.log(x))

        # Need dense quadrature for large M_pois and small x ~ c^{-1/2}: max frequency = M_pois * pi * c^{1/2} / 2
        # At c=61, c^{1/2} ~ 7.81, interval width ~ 7.81, so M_pois=400 has ~ 5000pi ~ 15700 rad => 2500 cycles!
        # Wait: let's use N_quad = 8000 for c=61, or test at interior x and with sufficient M_pois!
        xs, ws = simpson_nodes(xmin, xmax, 8000)
        phis = [phi(x) for x in xs]

        max_err_trunc = 0.0
        max_err_poisson = 0.0
        c_int = int(math.floor(c))
        M_pois = 400

        for idx in range(5):
            t = -a * 0.6 + idx * (1.2 * a / 4.0)
            x = math.exp(t)

            lhs_t = 0.0
            for n in range(1, c_int + 1, 2):
                lhs_t += chi4(n) / math.sqrt(n) * f(t + math.log(n))
            lhs_x = (x ** -0.5) * lhs_t

            rhs_x = 0.0
            n = 1
            while n * x <= xmax:
                rhs_x += chi4(n) * phi(n * x)
                n += 2
            max_err_trunc = max(max_err_trunc, abs(lhs_x - rhs_x))

            pois = 0.0
            for m in range(1, M_pois + 1, 2):
                k = m * math.pi / (2.0 * x)
                integral = sum(w * p * math.sin(k * y) for y, w, p in zip(xs, ws, phis))
                pois += chi4(m) * integral
            pois /= x
            max_err_poisson = max(max_err_poisson, abs(lhs_x - pois))

        print(f"c={c:4.1f}: |U L_c^* U^* phi - sum_{{n>=1}} chi4(n) phi(nx)| = {max_err_trunc:.3e}, "
              f"|Poisson mod 4 (M={M_pois}) - LHS| = {max_err_poisson:.3e}")

def test_2_theta_and_arch():
    print("\n=== Test 2: Mellin/Fourier symbol of K_sin, Theta(xi), and A_arch ===")
    for xi in [0.0, 0.7, 2.5, 8.0, 15.0]:
        z = mp.mpf("0.5") + 1j * mp.mpf(xi)
        mellin_val = (mp.pi / 2) ** (-z) * mp.gamma(z) * mp.sin(mp.pi * z / 2)
        th_val = theta_symbol(xi)
        err = abs(mellin_val - th_val)
        dth = mp.diff(theta_symbol, mp.mpf(xi))
        log_der = -1j * dth / th_val
        aa = a_arch_symbol(xi)
        print(f"  xi={xi:4.1f}: |Mellin - Theta| = {mp.nstr(err, 3)}, |Theta| = {mp.nstr(abs(th_val), 15)}, "
              f"|-i Theta'/Theta - a_arch| = {mp.nstr(abs(log_der - aa), 3)}")

    def f_gauss(t):
        return math.exp(-t * t) * (1.0 + 0.4 * math.sin(1.7 * t))

    def f_hat(xi):
        g0 = mp.sqrt(mp.pi) * mp.exp(-xi * xi / 4)
        gp = mp.sqrt(mp.pi) * mp.exp(-(xi - mp.mpf("1.7")) ** 2 / 4)
        gm = mp.sqrt(mp.pi) * mp.exp(-(xi + mp.mpf("1.7")) ** 2 / 4)
        return g0 + mp.mpf("0.4") * (gp - gm) / (2j)

    t0 = 0.35
    ss, ws = simpson_nodes(-6.0, 6.0, 1200)
    ksin_val = sum(w * math.exp(0.5 * (s - t0)) * math.sin(0.5 * math.pi * math.exp(s - t0)) * f_gauss(s)
                   for s, w in zip(ss, ws))

    xis, wxi = simpson_nodes(-12.0, 12.0, 400)
    theta_D_val = sum(w * theta_symbol(xi) * f_hat(mp.mpf(xi)) * mp.exp(1j * xi * t0)
                      for xi, w in zip(xis, wxi)) / (2 * mp.pi)
    print(f"  At t={t0}: |K_sin(f) - Theta(D)(f)| = {mp.nstr(abs(ksin_val - theta_D_val), 4)}")

    a_arch_val = sum(w * a_arch_symbol(xi) * f_hat(mp.mpf(xi)) * mp.exp(1j * xi * t0)
                     for xi, w in zip(xis, wxi)) / (2 * mp.pi)

    def g_hat_fn(xi):
        xi_mp = mp.mpf(xi)
        return mp.diff(lambda w: theta_symbol(w) * f_hat(w), xi_mp) * (1j / theta_symbol(xi_mp))

    th_mt_th_val = sum(w * g_hat_fn(xi) * mp.exp(1j * xi * t0)
                       for xi, w in zip(xis, wxi)) / (2 * mp.pi)
    diff_val = t0 * f_gauss(t0) - th_mt_th_val
    print(f"  At t={t0}: |A_arch(f) - (M_t - Theta^* M_t Theta)(f)| = {mp.nstr(abs(a_arch_val - diff_val), 4)}")

def test_3_infinite_identity():
    print("\n=== Test 3: Exact identity L_infty^* = Theta(D) L_infty on ALL of R for f supported in [-a,a] ===")
    c = 14.0
    a = 0.5 * math.log(c)
    lim = a * 0.90
    def f(t):
        if abs(t) >= lim:
            return 0.0
        u = t / lim
        return math.exp(-1.0 / (1.0 - u * u))

    ss, ws = simpson_nodes(-lim, lim, 4000)
    fs = [f(s) for s in ss]

    for t_test in [-1.5, -0.5, 0.3, 1.5, 2.0]:
        lstar_f = 0.0
        n = 1
        while t_test + math.log(n) <= lim:
            lstar_f += chi4(n) / math.sqrt(n) * f(t_test + math.log(n))
            n += 2

        pois_t = 0.0
        for m in range(1, 500, 2):
            val_m = sum(w * math.exp(0.5 * (s - t_test)) * math.sin(0.5 * m * math.pi * math.exp(s - t_test)) * fv
                        for s, w, fv in zip(ss, ws, fs))
            pois_t += chi4(m) * val_m
        print(f"  t={t_test:5.2f} (|t|<=a={abs(t_test)<=a}): L_infty^* f(t) = {lstar_f:12.8f}, "
              f"(Theta(D) L_infty f)(t) = {pois_t:12.8f}, diff = {abs(lstar_f - pois_t):.3e}")

if __name__ == "__main__":
    test_1_poisson_mod4()
    test_2_theta_and_arch()
    test_3_infinite_identity()
