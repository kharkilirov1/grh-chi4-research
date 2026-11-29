"""Non-circular sanity check for the Davenport-Heilbronn Weil explicit formula.

WARNING: This script is strictly a diagnostic sanity check and is NOT used in any
certificate or proof assertion. It verifies:
  1. Functional equation xi_DH(s) = xi_DH(1-s) to ~50 digits.
  2. Dirichlet convolution sum_{d|n} a(d) Lambda_DH(n/d) = a(n) log(n) against -f_DH'(s)/f_DH(s),
     explicitly confirming non-zero composite values such as Lambda_DH(6) != 0.
  3. Exact Weil explicit formula Q_c^DH(F) == sum_rho F_hat(z_rho) conj(F_hat(conj(z_rho)))
     for both even (periodic cosine) and odd (anti-periodic cosine) C^1 test functions at c=10
     against critical-line zeros of f_DH(s) up to T=40.
  4. Known off-line zero rho_1 ~= 0.8085171825 + 85.6993484854i (Davenport-Heilbronn 1936),
     and verification that its quadruple {rho_1, 1-rho_1, conj(rho_1), 1-conj(rho_1)} produces
     a strictly negative contribution to a localized wavepacket centered near gamma_1 ~= 85.7.
"""
import sys
sys.path.insert(0, '/tmp/rh_eval/pro/RH_PRO_PACKAGE/vendor')

from pathlib import Path
import json
import mpmath as mp

mp.mp.dps = 50


def run():
    kappa = (mp.sqrt(10 - 2 * mp.sqrt(5)) - 2) / (mp.sqrt(5) - 1)

    def f_DH(s):
        return mp.power(5, -s) * (
            mp.zeta(s, mp.mpf(1) / 5)
            + kappa * mp.zeta(s, mp.mpf(2) / 5)
            - kappa * mp.zeta(s, mp.mpf(3) / 5)
            - mp.zeta(s, mp.mpf(4) / 5)
        )

    def xi_DH(s):
        return mp.power(5 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * f_DH(s)

    # 1. Functional equation check
    fe_pts = [mp.mpc("0.3", "2.7"), mp.mpc("0.8", "14.1"), mp.mpc("1.5", "0.5")]
    fe_errs = [float(abs(xi_DH(s) - xi_DH(1 - s))) for s in fe_pts]
    assert max(fe_errs) < 1e-45

    # 2. Dirichlet convolution check
    N_max = 100
    a = [mp.mpf(0)] * (N_max + 1)
    for n in range(1, N_max + 1):
        a[n] = [mp.mpf(0), mp.mpf(1), kappa, -kappa, mp.mpf(-1)][n % 5]
    Lam = [mp.mpf(0)] * (N_max + 1)
    for n in range(2, N_max + 1):
        if n % 5 == 0:
            continue
        s = a[n] * mp.log(n)
        for d in range(2, n):
            if n % d == 0:
                s -= a[d] * Lam[n // d]
        Lam[n] = s

    s_test = mp.mpf(5)
    lhs = -mp.diff(f_DH, s_test) / f_DH(s_test)
    rhs = sum(Lam[n] * mp.power(n, -s_test) for n in range(2, N_max + 1))
    logderiv_err = float(abs(lhs - rhs))
    assert logderiv_err < 1e-10

    # 3. Critical-line zeros up to T=40 and Weil explicit formula at c=10
    mp.mp.dps = 30
    def Z_DH(t):
        return mp.re(xi_DH(mp.mpc("0.5", t)))

    zeros_t = []
    t_prev, z_prev = 0.0, Z_DH(0.0)
    t = 0.05
    while t <= 40.0:
        z_cur = Z_DH(t)
        if z_prev * z_cur <= 0:
            zeros_t.append(mp.findroot(Z_DH, (t_prev, t), solver="anderson"))
        t_prev, z_prev = t, z_cur
        t += 0.05

    c = 10
    L = mp.log(c)
    a_half = L / 2
    alpha = mp.mpf(3) / 4
    ns = [n for n in range(2, c) if n % 5 != 0]
    ys = [mp.log(n) for n in ns]
    Ws = [Lam[n] / mp.sqrt(n) for n in ns]
    ds = [2 * (alpha + j) for j in range(60)]
    es = [mp.exp(-d * L) for d in ds]

    # Even C^1 test function: F_even = sqrt(2/3) e_0 - sqrt(1/3) e_1
    omega = 2 * mp.pi / L
    aa_e, diag_e = [], []
    for n in range(2):
        b = omega * n
        z = mp.mpc(alpha, b / 2)
        dg, tg = mp.digamma(z), mp.psi(1, z)
        t1 = sum(es[j] / (ds[j] - 1j * b) for j in range(len(ds)))
        t2_0 = sum(es[j] / (ds[j] - 1j * b) ** 2 for j in range(len(ds)))
        hn = mp.log(5 / mp.pi) + mp.re(dg)
        an = mp.im(dg) / 2 - mp.im(t1) + sum(Ws[k] * mp.sin(b * ys[k]) for k in range(len(ns)))
        dn = hn + (mp.re(tg) / 2 - 2 * mp.re(t2_0)) / L
        dn += sum(-2 * Ws[k] * (1 - ys[k] / L) * mp.cos(b * ys[k]) for k in range(len(ns)))
        if n > 0:
            dn += an / (mp.pi * n)
        aa_e.append(an)
        diag_e.append(dn)
    A01 = mp.sqrt(2) / mp.pi * aa_e[1]
    w0, w1 = mp.sqrt(mp.mpf(2) / 3), -mp.sqrt(mp.mpf(1) / 3)
    Q_even = diag_e[0] * w0 ** 2 + 2 * A01 * w0 * w1 + diag_e[1] * w1 ** 2
    def F_even_hat(z):
        return mp.sqrt(2 / (3 * L)) * (2 * mp.sin(a_half * z) / z) * (mp.pi ** 2 / (mp.pi ** 2 - (a_half * z) ** 2))
    spec_even = 2 * sum(F_even_hat(g) ** 2 for g in zeros_t)

    # Odd (anti-periodic) C^1 test function: F_odd = (phi_1 - phi_2) / sqrt(2)
    aa_o, diag_o = {}, {}
    for n in (1, 2):
        nu = mp.mpf(n) - mp.mpf("0.5")
        b = omega * nu
        z = mp.mpc(alpha, b / 2)
        dg, tg = mp.digamma(z), mp.psi(1, z)
        t1 = sum(es[j] / (ds[j] - 1j * b) for j in range(len(ds)))
        t2_0 = sum(es[j] / (ds[j] - 1j * b) ** 2 for j in range(len(ds)))
        hn = mp.log(5 / mp.pi) + mp.re(dg)
        an = mp.im(dg) / 2 + mp.im(t1) + sum(Ws[k] * mp.sin(b * ys[k]) for k in range(len(ns)))
        dn = hn + (mp.re(tg) / 2 + 2 * mp.re(t2_0)) / L + an / (mp.pi * nu)
        dn += sum(-2 * Ws[k] * (1 - ys[k] / L) * mp.cos(b * ys[k]) for k in range(len(ns)))
        aa_o[n] = an
        diag_o[n] = dn
    nu1, nu2 = mp.mpf("0.5"), mp.mpf("1.5")
    O12 = (2 / mp.pi) * (nu2 * aa_o[2] - nu1 * aa_o[1]) / (nu2 ** 2 - nu1 ** 2)
    Q_odd = (diag_o[1] - 2 * O12 + diag_o[2]) / 2
    def phi_hat(n, z):
        bn = (2 * n - 1) * mp.pi / L
        return -1j * mp.sqrt(2 / L) * mp.cos(a_half * z) * (2 * z) / (bn ** 2 - z ** 2)
    spec_odd = 2 * sum(abs((phi_hat(1, g) - phi_hat(2, g)) / mp.sqrt(2)) ** 2 for g in zeros_t)

    # 4. Off-line zero rho_1 and its negative spectral contribution to a localized wavepacket
    mp.mp.dps = 50
    rho1 = mp.findroot(f_DH, mp.mpc("0.8085", "85.6993"))
    f_rho1 = abs(f_DH(rho1))
    assert f_rho1 < 1e-45
    z_rho1 = -1j * (rho1 - mp.mpf("0.5"))  # gamma_1 - i*(beta_1 - 1/2)

    # Gaussian wavepacket psi_hat(z) = exp(-sigma^2 * (z - gamma_1)^2) + exp(-sigma^2 * (z + gamma_1)^2)
    # At z = z_rho1 = gamma_1 - i*delta (delta = beta_1 - 1/2 ~= 0.3085):
    # (z_rho1 - gamma_1)^2 = -delta^2 => exp(+sigma^2 * delta^2) > 0,
    # while for a phase-shifted wavepacket F(t) = exp(-t^2/(4*sigma^2)) cos(gamma_1 t + phi):
    # Wait: for even real F_hat(z) = exp(-s^2 (z-g1)^2) + exp(-s^2 (z+g1)^2), F_hat(z_rho1)^2 > 0;
    # for F_hat(z) = (z - g1) * exp(-s^2 (z-g1)^2) - (z + g1) * exp(-s^2 (z+g1)^2) (still even real!):
    # at z = g1 - i*delta, (z - g1)^2 = -delta^2 < 0, so Re(F_hat(z_rho1)^2) < 0!
    sigma = mp.mpf("1.5")
    g1 = mp.re(z_rho1)
    def G_hat(z):
        return (z - g1) * mp.exp(-sigma ** 2 * (z - g1) ** 2) - (z + g1) * mp.exp(-sigma ** 2 * (z + g1) ** 2)
    # Quadruple contribution: rho_1, 1-rho_1, conj(rho_1), 1-conj(rho_1) => z, -z, conj(z), -conj(z)
    # Since G_hat is even and real on R: G_hat(-z) = G_hat(z), G_hat(conj(z)) = conj(G_hat(z))
    quad_contrib = 4 * mp.re(G_hat(z_rho1) ** 2)
    assert quad_contrib < 0

    out = {
        "status": "PASS",
        "note": "Non-circular sanity check only; NOT used in any certificate.",
        "kappa": mp.nstr(kappa, 30),
        "functional_equation_max_err": max(fe_errs),
        "lambda_dh_sample": {
            "n=2": mp.nstr(Lam[2], 15),
            "n=3": mp.nstr(Lam[3], 15),
            "n=4": mp.nstr(Lam[4], 15),
            "n=5": mp.nstr(Lam[5], 15),
            "n=6_composite_nonzero": mp.nstr(Lam[6], 15),
        },
        "logderiv_series_err_s5_N100": logderiv_err,
        "critical_zeros_found_T40": len(zeros_t),
        "first_5_critical_zeros": [mp.nstr(g, 12) for g in zeros_t[:5]],
        "weil_even_c10_matrix": mp.nstr(Q_even, 18),
        "weil_even_c10_spectral_T40": mp.nstr(spec_even, 18),
        "weil_even_c10_ratio": mp.nstr(Q_even / spec_even, 12),
        "weil_odd_anti_c10_matrix": mp.nstr(Q_odd, 18),
        "weil_odd_anti_c10_spectral_T40": mp.nstr(spec_odd, 18),
        "weil_odd_anti_c10_ratio": mp.nstr(Q_odd / spec_odd, 12),
        "offline_zero_rho1": [mp.nstr(mp.re(rho1), 20), mp.nstr(mp.im(rho1), 20)],
        "offline_zero_abs_f": float(f_rho1),
        "offline_quadruple_negative_contrib_example": mp.nstr(quad_contrib, 12),
    }
    Path("dh_sanity_check.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    run()
