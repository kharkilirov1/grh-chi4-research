"""Probe Argon's Step 2 Sum-of-Squares decomposition on v0, u0_odd, v1 for Q_c (chi_4)."""
import mpmath as mp
from check_argon_and_dh import build_full

mp.mp.dps = 55

for c, N in [(14, 60), (28, 100)]:
    Q_ev, A_ev_raw, Q_od, A_od_raw, L = build_full(c, N, 55, 'chi4')
    E_ev, V_ev = mp.eigsy(Q_ev)
    E_od, V_od = mp.eigsy(Q_od)

    # Note: in build_full, A_ev_raw = Q_ev(without_p) + theta_gt2 * I = A_a + S_a * I.
    # Let's compute <A_ev_raw v, v> and <Q_ev v, v> - <A_ev_raw v, v> (= - <P_chi v, v>)!
    # Also compute sum_{2 < p <= c} log(p) * kappa_p^+ where kappa_p^+ = (sqrt(p)+1)/(sqrt(p)-1)
    from math import isqrt
    primes = [p for p in range(3, c + 1) if all(p % d for d in range(2, isqrt(p) + 1))]
    sum_logp_kappa_plus = sum(mp.log(p) * (mp.sqrt(p) + 1) / (mp.sqrt(p) - 1) for p in primes)
    sum_logp = sum(mp.log(p) for p in primes)

    print(f"\n=== c = {c} (N = {N}) ===")
    print(f"sum(log p) = {mp.nstr(sum_logp, 6)}, sum(log p * kappa_p^+) = {mp.nstr(sum_logp_kappa_plus, 6)}")

    for name, E_val, vec, A_mat, Q_mat in [
        ("v0_even", E_ev[0], [V_ev[i, 0] for i in range(N + 1)], A_ev_raw, Q_ev),
        ("v1_even", E_ev[1], [V_ev[i, 1] for i in range(N + 1)], A_ev_raw, Q_ev),
        ("u0_odd ", E_od[0], [V_od[i, 0] for i in range(N)], A_od_raw, Q_od),
    ]:
        dim = len(vec)
        arch_plus_S = sum(vec[i] * sum(A_mat[i, j] * vec[j] for j in range(dim)) for i in range(dim))
        # Recall: Q = (A_a + sum log p) - sum (log p) K_p, and A_mat = A_a + sum log p.
        # In Argon's SOS: Q = (A_a + sum log p - sum log p * kappa_p^+) + sum log p * c_p^+ * (D_p K_p D_p^*)
        # So: arch_tilde = arch_plus_S - sum_logp_kappa_plus, and sos_term = E_val - arch_tilde >= 0!
        arch_tilde = arch_plus_S - sum_logp_kappa_plus
        sos_term = E_val - arch_tilde
        print(f"  {name}: E = {mp.nstr(E_val, 5):>12} | <A_a+S> = {mp.nstr(arch_plus_S, 8):>11} | <A_a+S_tilde> = {mp.nstr(arch_tilde, 8):>11} | SOS = {mp.nstr(sos_term, 8):>11}")
