"""Verify Opus's J / J* factorization and Gamma, kappa, nu_0 values at c = 14, 28."""
import mpmath as mp
from check_argon_and_dh import build_full

mp.mp.dps = 55

for c, N in [(14, 80), (28, 120)]:
    Q_ev, _, Q_od, _, L = build_full(c, N, 55, 'chi4')
    E_ev, V_ev = mp.eigsy(Q_ev)
    E_od, V_od = mp.eigsy(Q_od)

    # e0^\perp in Q_ev is simply indices 1..N!
    Q_perp = Q_ev[1:, 1:]
    E_perp, V_perp = mp.eigsy(Q_perp)
    nu0 = E_perp[0]

    # Basis in check_argon_and_dh.py:
    # Even: e_0 = 1/sqrt(L), e_k(t) = sqrt(2/L) cos(w_k t), w_k = 2*pi*k/L (k=1..N)
    # Odd:  s_k(t) = sqrt(2/L) sin(w_k t) (k=1..N)
    # Check J on odd s_k(t): (J s_k)(t) = int_{-a}^t sqrt(2/L) sin(w_k s) ds
    # = sqrt(2/L) * [-cos(w_k s)/w_k]_{-a}^t = sqrt(2/L) * ((-1)^k - cos(w_k t)) / w_k
    #Wait: w_k * a = pi * k, so cos(w_k * (-a)) = cos(-pi*k) = (-1)^k!
    # Thus (J s_k)(t) = ((-1)^k / w_k) * sqrt(2) * e_0(t) - (1 / w_k) * e_k(t)!
    # Let's compute Ju_0 for u_0 = V_od[:, 0]:
    w_base = 2 * mp.pi / L
    u0 = [V_od[k - 1, 0] for k in range(1, N + 1)]
    Ju0 = [mp.mpf(0)] * (N + 1)
    for k in range(1, N + 1):
        wk = w_base * k
        sgn = -1 if (k & 1) else 1
        Ju0[0] += u0[k - 1] * sgn * mp.sqrt(2) / wk
        Ju0[k] = -u0[k - 1] / wk

    norm_Ju0_sq = sum(x * x for x in Ju0)
    kappa = norm_Ju0_sq  # since ||u0||^2 = 1
    Q_Ju0 = sum(Ju0[i] * sum(Q_ev[i, j] * Ju0[j] for j in range(N + 1)) for i in range(N + 1))
    Gamma2 = E_od[0] / Q_Ju0
    Gamma = mp.sqrt(Gamma2)

    # Check J* on v_* in e_0^\perp (v_* = V_perp[:, 0], modes 1..N):
    # (J* e_k)(t) = int_0^t sqrt(2/L) cos(w_k s) ds = sqrt(2/L) sin(w_k t) / w_k = s_k(t) / w_k!
    v_star = [V_perp[k - 1, 0] for k in range(1, N + 1)]
    Jstar_v = [v_star[k - 1] / (w_base * k) for k in range(1, N + 1)]
    kappa_star = sum(x * x for x in Jstar_v)
    Q_Jstar_v = sum(Jstar_v[i] * sum(Q_od[i, j] * Jstar_v[j] for j in range(N)) for i in range(N))
    Gamma_star2 = nu0 / Q_Jstar_v
    Gamma_star = mp.sqrt(Gamma_star2)

    T_c = mp.pi * c / 2
    print(f"\n=== c = {c} (N = {N}, T_c = {float(T_c):.2f}) ===")
    print(f"  lam0_ev = {mp.nstr(E_ev[0], 6)}, lam0_od = {mp.nstr(E_od[0], 6)}, nu0 = {mp.nstr(nu0, 6)}, lam1_ev = {mp.nstr(E_ev[1], 6)}")
    print(f"  kappa      = {mp.nstr(kappa, 5)}, Gamma      = {mp.nstr(Gamma, 5)} (Gamma / T_c = {mp.nstr(Gamma / T_c, 4)})")
    print(f"  kappa_star = {mp.nstr(kappa_star, 5)}, Gamma_star = {mp.nstr(Gamma_star, 5)} (Gamma_star / T_c = {mp.nstr(Gamma_star / T_c, 4)})")
    print(f"  Product: (Gamma^2 * kappa) = {mp.nstr(Gamma2 * kappa, 5)}, (Gamma_star^2 * kappa_star) = {mp.nstr(Gamma_star2 * kappa_star, 5)}")
