"""Outward interval certificate (mpmath.iv) for full infinite-dimensional positivity
Q_c^DH > 0 on L^2([-a, a]) = L^2_even([-a, a]) (+) L^2_odd([-a, a]), a = (log c)/2.

No numerical eigensolver or unverified special function is trusted.
  - Both even sector (periodic cosines e_m(x) = t_m/sqrt(L) cos(2*pi*m*x/L), m >= 0)
    and odd sector (anti-periodic half-integer cosines phi_m(x) = sqrt(2/L) cos((2m-1)*pi*x/L), m >= 1)
    admit positive decompositions Q_arch = D + G with G >= 0.
  - The arithmetic shift operator P_DH is bounded in operator norm ||P_DH|| <= B via
    an interval-certified exact-partition step-weight Schur test (or cosh weight).
  - The infinite tail n > M is eliminated via Schur complement:
      B_0^* C^{-1} B_0 <= sum_{n=M+1}^Z b^(n) b^(n)* / (h_n - B) + tail(n > Z).
    The finite prefix M < n <= Z is computed as an exact integer Gram product on a 10^-grid
    with certified Frobenius norm error correction; the infinite tail n > Z is bounded by
    the explicit rank-1 geometric series + scalar remainder eta*I.
  - Interval LDL decomposition certifies 0 negative pivots for S = A - K_bar in BOTH sectors,
    proving strictly Q_c^DH > 0 on the entire infinite-dimensional space L^2([-a, a]).
"""
import sys
sys.path.insert(0, '/tmp/rh_eval/pro/RH_PRO_PACKAGE/vendor')
sys.path.insert(0, '/tmp/rh_eval/pro/RH_PRO_PACKAGE/rh_energy_stage4')

from fractions import Fraction
from math import comb
from pathlib import Path
import argparse
import json
import time
import mpmath as mp
from prime_step_bound import step_weight_ratios

iv = mp.iv


def bernoulli_numbers(n):
    out = [Fraction(1)]
    for m in range(1, n + 1):
        out.append(-sum(Fraction(comb(m + 1, k)) * out[k] for k in range(m)) / Fraction(m + 1))
    return out


def rat(x):
    return iv.mpf(x.numerator) / x.denominator


def dyadic_floor(v, scale):
    sign, mantissa, exponent, _ = v
    n = (-mantissa if sign else mantissa) * scale
    return n * (1 << exponent) if exponent >= 0 else n // (1 << -exponent)


def dyadic_ceil(v, scale):
    sign, mantissa, exponent, _ = v
    n = (-mantissa if sign else mantissa) * scale
    return n * (1 << exponent) if exponent >= 0 else -((-n) // (1 << -exponent))


def outer(x, digits=40):
    H = 10 ** digits
    return [str(Fraction(dyadic_floor(x._mpi_[0], H), H)),
            str(Fraction(dyadic_ceil(x._mpi_[1], H), H))]


def upper_rational(x, digits=30):
    H = 10 ** digits
    return Fraction(dyadic_ceil(x._mpi_[1], H), H)


def digest_iv(x, terms, shift, Bs):
    """psi_0 and psi_1 via shift + Euler--Maclaurin with explicit remainders."""
    w = x + shift
    psi = iv.ln(w) - 1 / (2 * w)
    trig = 1 / w + 1 / (2 * w * w)
    for k in range(1, terms + 1):
        b = rat(Bs[2 * k])
        psi -= b / (2 * k * w ** (2 * k))
        trig += b / w ** (2 * k + 1)
    b = abs(rat(Bs[2 * terms]))
    e0 = b / (2 * terms * w.real ** (2 * terms))
    e1 = b / w.real ** (2 * terms + 1)
    for j in range(shift):
        psi -= 1 / (x + j)
        trig += 1 / (x + j) ** 2
    psi += iv.mpc(iv.mpf([-1, 1]) * e0, iv.mpf([-1, 1]) * e0)
    trig += iv.mpc(iv.mpf([-1, 1]) * e1, iv.mpf([-1, 1]) * e1)
    return psi, trig


def compute_lambda_dh_iv(N_max):
    s5 = iv.sqrt(5)
    kappa = (iv.sqrt(10 - 2 * s5) - 2) / (s5 - 1)
    a = [iv.mpf(0)] * (N_max + 1)
    for n in range(1, N_max + 1):
        r = n % 5
        if r == 1:
            a[n] = iv.mpf(1)
        elif r == 2:
            a[n] = kappa
        elif r == 3:
            a[n] = -kappa
        elif r == 4:
            a[n] = iv.mpf(-1)
    Lam = [iv.mpf(0)] * (N_max + 1)
    for n in range(2, N_max + 1):
        if n % 5 == 0:
            Lam[n] = iv.mpf(0)
            continue
        s = a[n] * iv.ln(n)
        for d in range(2, n):
            if n % d == 0:
                s -= a[d] * Lam[n // d]
        Lam[n] = s
    return kappa, Lam


def ldl_positive_iv(A, label):
    """Interval LDL verifying all pivots are strictly positive."""
    n = len(A)
    D = []
    L = [[iv.mpf(0)] * n for _ in range(n)]
    min_pivot_lo = None
    for k in range(n):
        d = A[k][k] - sum(L[k][j] * L[k][j] * D[j] for j in range(k))
        if not (d > 0):
            raise ArithmeticError(f"{label}: non-positive or undecided LDL pivot {k}: {d}")
        if min_pivot_lo is None or d._mpi_[0] < min_pivot_lo._mpi_[0]:
            min_pivot_lo = d
        D.append(d)
        L[k][k] = iv.mpf(1)
        for i in range(k + 1, n):
            L[i][k] = (A[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))) / d
    return {"positive_pivots": n, "negative_pivots": 0, "min_pivot": outer(min_pivot_lo, 25)}


def certify_sector_iv(sector, c_frac, M, Z, J, B, B_exact, L, pr, Bs, es, rem1, rem2,
                      terms=48, shift=160, grid_digits=85, s_lower="0"):
    """Certify Q_c^DH >= s_lower * I on the given infinite-dimensional sector ('even' or 'odd')."""
    t0 = time.monotonic()
    q = iv.mpf(5)
    alpha = iv.mpf(3) / 4
    omega = 2 * iv.pi / L
    is_even = (sector == "even")
    n_start = 0 if is_even else 1
    dim = (M + 1) if is_even else M

    h = {}
    aa = {}
    diag = {}
    for n in range(n_start, Z + 2):
        nu = iv.mpf(n) if is_even else (iv.mpf(n) - iv.mpf(1) / 2)
        b = omega * nu
        dg, tg = digest_iv(iv.mpc(alpha, b / 2), terms, shift, Bs)
        t1 = iv.mpc(0)
        t2_0 = iv.mpc(0)
        for k, e in enumerate(es):
            d = iv.mpc(2 * (alpha + k), -b)
            inv_d = 1 / d
            t1 += e * inv_d
            if n <= M:
                t2_0 += e * inv_d * inv_d
        t1 += iv.mpc(iv.mpf([-1, 1]) * rem1, iv.mpf([-1, 1]) * rem1)
        if n <= M:
            # |sum_{k>=tail} e^{-d_k L}/(d_k - i b)^2| <= elast / dlast^2 / (1 - e^{-2L}) <= rem2
            t2_0 += iv.mpc(iv.mpf([-1, 1]) * rem2, iv.mpf([-1, 1]) * rem2)
        hn = iv.ln(q / iv.pi) + dg.real
        if is_even:
            an = dg.imag / 2 - t1.imag + sum(W * iv.sin(b * y) for _, y, W in pr)
        else:
            an = dg.imag / 2 + t1.imag + sum(W * iv.sin(b * y) for _, y, W in pr)
        h[n] = hn
        aa[n] = an
        if n <= M:
            if is_even:
                dn = hn + (tg.real / 2 - 2 * t2_0.real) / L
                dn += sum(-2 * W * (1 - y / L) * iv.cos(b * y) for _, y, W in pr)
                if n > 0:
                    dn += an / (iv.pi * n)
            else:
                dn = hn + (tg.real / 2 + 2 * t2_0.real) / L + an / (iv.pi * nu)
                dn += sum(-2 * W * (1 - y / L) * iv.cos(b * y) for _, y, W in pr)
            diag[n] = dn

    beta = h[M + 1] - B
    betaZ = h[Z + 1] - B
    assert beta > 0 and betaZ > 0, f"{sector}: beta={beta}, betaZ={betaZ} not positive"

    def entry(m_idx, n_idx):
        if m_idx == n_idx:
            return diag[m_idx]
        if n_idx < m_idx:
            m_idx, n_idx = n_idx, m_idx
        if is_even:
            scale = iv.sqrt(2) if m_idx == 0 else iv.mpf(2)
            return scale / iv.pi * (n_idx * aa[n_idx] - m_idx * aa[m_idx]) / (n_idx * n_idx - m_idx * m_idx)
        else:
            num = iv.mpf(m_idx) - iv.mpf(1) / 2
            nun = iv.mpf(n_idx) - iv.mpf(1) / 2
            return (iv.mpf(2) / iv.pi) * (nun * aa[n_idx] - num * aa[m_idx]) / (nun * nun - num * num)

    indices = list(range(n_start, M + 1))
    A = [[entry(m, n) for n in indices] for m in indices]

    # Exact integer Gram product for M < n <= Z
    H = 10 ** grid_digits
    X = [[0] * (Z - M) for _ in range(dim)]
    max_err_units = 0
    for col, n in enumerate(range(M + 1, Z + 1)):
        denom = iv.sqrt(h[n] - B)
        for row, m in enumerate(indices):
            x = entry(m, n) / denom
            lo = dyadic_floor(x._mpi_[0], H)
            hi = dyadic_ceil(x._mpi_[1], H)
            mid = (lo + hi) // 2
            err = max(mid - lo, hi - mid)
            if err > max_err_units:
                max_err_units = err
            X[row][col] = mid
    assert max_err_units <= 4, f"{sector}: increase dps (max_err_units={max_err_units})"
    normX = iv.sqrt(sum(x * x for row in X for x in row)) / H
    errX = iv.mpf(max_err_units) / H * iv.sqrt(dim * (Z - M))
    gamma = upper_rational(2 * normX * errX + errX ** 2, grid_digits)

    K = [[iv.mpf(0)] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(i, dim):
            s = sum(x * y for x, y in zip(X[i], X[j]))
            K[i][j] = K[j][i] = iv.mpf(s) / (H * H)
        K[i][i] += rat(gamma)

    # Analytic geometric-series tail bound for n > Z
    if is_even:
        C0 = iv.pi / 4 + sum(abs(W) for _, _, W in pr)
        r = iv.mpf(M) / Z
        pref = 4 / (iv.pi ** 2 * (1 - r * r) * betaZ)
        for j in range(J):
            u = [(iv.mpf(1) if m == 0 else iv.sqrt(2)) * (iv.mpf(m) / M) ** (2 * j) for m in indices]
            v = [u[idx] * indices[idx] * aa[indices[idx]] / M for idx in range(dim)]
            cu = pref * C0 * C0 * r ** (2 * j) / (Z * (2 * j + 1))
            cv = pref * r ** (2 * j + 2) / (Z * (2 * j + 3))
            for i in range(dim):
                for k in range(i, dim):
                    K[i][k] += cu * u[i] * u[k] + cv * v[i] * v[k]
                    K[k][i] = K[i][k]
        rem = pref * (2 * M + 1) * C0 * C0 / Z * r ** (2 * J) / (1 - r * r) * (
            1 / iv.mpf(2 * J + 1) + r * r / iv.mpf(2 * J + 3)
        )
    else:
        C0 = (iv.pi / 4) * (1 + iv.exp(-iv.mpf(3) * L / 2)) + sum(abs(W) for _, _, W in pr)
        nuM = iv.mpf(M) - iv.mpf(1) / 2
        nuZ = iv.mpf(Z) - iv.mpf(1) / 2
        r = nuM / nuZ
        pref = 8 / (iv.pi ** 2 * (1 - r * r) * betaZ)
        for j in range(J):
            u = [((iv.mpf(m) - iv.mpf(1) / 2) / nuM) ** (2 * j) for m in indices]
            v = [u[idx] * ((iv.mpf(indices[idx]) - iv.mpf(1) / 2) / nuM) * aa[indices[idx]] for idx in range(dim)]
            cu = pref * C0 * C0 * r ** (2 * j) / (nuZ * (2 * j + 1))
            cv = pref * r ** (2 * j + 2) / (nuZ * (2 * j + 3))
            for i in range(dim):
                for k in range(i, dim):
                    K[i][k] += cu * u[i] * u[k] + cv * v[i] * v[k]
                    K[k][i] = K[i][k]
        rem = pref * M * C0 * C0 / nuZ * r ** (2 * J) / (1 - r * r) * (
            1 / iv.mpf(2 * J + 1) + r * r / iv.mpf(2 * J + 3)
        )
    for i in range(dim):
        K[i][i] += rem

    s0 = rat(Fraction(s_lower))
    assert s0 < beta
    kappa_s = beta / (beta - s0) if s0 > 0 else iv.mpf(1)
    S = [[A[i][j] - kappa_s * K[i][j] - (s0 if i == j else 0) for j in range(dim)] for i in range(dim)]
    ldl_info = ldl_positive_iv(S, f"{sector} c={c_frac}")
    return {
        "sector": sector,
        "basis": "periodic cosines e_m (m=0..M)" if is_even else "anti-periodic half-integer cosines phi_m (m=1..M)",
        "M": M,
        "Z": Z,
        "J": J,
        "beta": outer(beta, 30),
        "beta_Z": outer(betaZ, 30),
        "C0_bound": outer(C0, 30),
        "integer_prefix_max_err_units": max_err_units,
        "integer_prefix_error_bound": str(gamma),
        "tail_remainder_I": outer(rem, 60),
        "lower_bound_s0": s_lower,
        "ldl": ldl_info,
        "seconds": round(time.monotonic() - t0, 2),
    }


def run(c_str, M, Z, J=24, step_bound=4, dps=120, grid_digits=85, s_even="0", s_odd="0", out_file=None):
    start = time.monotonic()
    iv.dps = dps
    c_frac = Fraction(c_str)
    c = rat(c_frac)
    L = iv.ln(c)
    alpha = iv.mpf(3) / 4
    N_int = (c_frac.numerator - 1) // c_frac.denominator
    kappa, Lam = compute_lambda_dh_iv(N_int)
    pr = []
    for n in range(2, N_int + 1):
        if n % 5 != 0:
            pr.append((n, iv.ln(n), Lam[n] / iv.sqrt(n)))

    # Interval-certified step-weight Schur bound for ||P_DH||
    ratios, n_intervals = step_weight_ratios(c_frac, [(n, abs(W)) for n, _, W in pr], step_bound)
    B_exact = max(upper_rational(x, 30) for x in ratios)
    B = rat(B_exact)
    assert all(x <= B for x in ratios)
    print(f"c={c_frac}: step-{step_bound} Schur bound B <= {float(B_exact):.6f} ({n_intervals} intervals)", flush=True)

    terms, shift, tail_terms = 48, 160, 70
    Bs = bernoulli_numbers(2 * terms)
    es = [iv.exp(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = iv.exp(-dlast * L)
    rem1 = elast / dlast / (1 - iv.exp(-2 * L))
    rem2 = elast * (L / dlast + 1 / dlast ** 2) / (1 - iv.exp(-2 * L))

    even_res = certify_sector_iv("even", c_frac, M, Z, J, B, B_exact, L, pr, Bs, es, rem1, rem2,
                                 terms=terms, shift=shift, grid_digits=grid_digits, s_lower=s_even)
    print(f"  EVEN PASS ({even_res['seconds']}s)", flush=True)
    odd_res = certify_sector_iv("odd", c_frac, M, Z, J, B, B_exact, L, pr, Bs, es, rem1, rem2,
                                terms=terms, shift=shift, grid_digits=grid_digits, s_lower=s_odd)
    print(f"  ODD  PASS ({odd_res['seconds']}s)", flush=True)

    a_val = L / 2
    cert = {
        "status": "PASS",
        "arithmetic": f"mpmath.iv (dps={dps}) + exact integer Gram product (grid 10^-{grid_digits})",
        "c": str(c_frac),
        "c_decimal": float(c_frac),
        "a_half_log_c": outer(a_val, 30),
        "num_arithmetic_terms": len(pr),
        "kappa": outer(kappa, 40),
        "schur_step_bound_steps": step_bound,
        "schur_step_intervals": n_intervals,
        "B_exact": str(B_exact),
        "B_decimal": float(B_exact),
        "even_sector": even_res,
        "odd_sector": odd_res,
        "scope": "Unconditional strict positivity Q_c^DH > 0 on the FULL infinite-dimensional Hilbert space L^2([-a,a]) = L^2_even (+) L^2_odd; proves c_DH^natural > c.",
        "total_seconds": round(time.monotonic() - start, 2),
    }
    if out_file is None:
        out_file = f"dh_pos_c{c_str.replace('/', '_')}_certificate_iv.json"
    Path(out_file).write_text(json.dumps(cert, indent=2))
    print(f"FULL L^2 POSITIVITY PASS at c={c_frac} in {cert['total_seconds']}s -> {out_file}", flush=True)
    return cert


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", default="17")
    ap.add_argument("--M", type=int, default=150)
    ap.add_argument("--Z", type=int, default=1200)
    ap.add_argument("--J", type=int, default=24)
    ap.add_argument("--step-bound", type=int, default=4)
    ap.add_argument("--dps", type=int, default=120)
    ap.add_argument("--grid-digits", type=int, default=85)
    ap.add_argument("--s-even", default="0")
    ap.add_argument("--s-odd", default="0")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    run(args.c, args.M, args.Z, args.J, args.step_bound, args.dps, args.grid_digits, args.s_even, args.s_odd, args.out)
