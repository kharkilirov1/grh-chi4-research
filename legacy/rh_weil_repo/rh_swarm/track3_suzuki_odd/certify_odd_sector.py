"""Outward interval certificate for the full infinite-dimensional odd sector of Q_c (chi_4).

Proves rigorously that lambda_0^{odd}(Q_c) >= s_odd > E_even(w_c), closing the parity gap
of PROOF_continuum.md and certifying that the even ground state is the global simple
minimum of the full Weil operator Q_c on L^2(-a, a).

Mathematical structure (odd basis s_n(x) = sqrt(2/L) sin(b_n x), n >= 1, b_n = 2*pi*n/L):
  Q_c^{odd} = D^{odd} + G^{odd} - P_chi^{odd},
where:
  - D^{odd}_{nn} = h_n = log(q/pi) + Re psi_0(3/4 + i b_n / 2), strictly increasing in n >= 1.
  - G^{odd} <= 0 (NEGATIVE semidefinite on odd functions!) with exact kernel bound:
        ||G^{odd}|| <= G_bound := pi / (2 * (1 - exp(-3*L/2))).
  - ||P_chi^{odd}|| <= ||P_chi|| <= B (certified via weighted Schur test).
  - Hence on the infinite tail n > M:
        C_tail^{odd} >= D_tail - (B + G_bound) I >= beta_odd I,
    where beta_odd = h_{M+1} - B - G_bound > 0.
  - Off-diagonal coupling for n > m >= 1:
        b_m^{(n), odd} = (2 / pi) * (m * A_n - n * A_m) / (n^2 - m^2),
    and diagonal:
        Q^{odd}_{nn} = Q(n, n) - A_n / (pi * n).
  - Finite prefix M < n <= Z Gram product computed in exact integers with Frobenius error
    padding; infinite tail n > Z bounded in quadratic-form sense by rank-1 geometric series
    plus scalar remainder eta_odd * I.
  - Interval LDL decomposition certifies A^{odd} - s_odd I - kappa(s_odd) K_bar^{odd} > 0,
    proving lambda_0^{odd}(Q_c) >= s_odd on the entire infinite-dimensional odd sector.
"""
import sys
from pathlib import Path
from fractions import Fraction
import argparse
import json
import time

# Prefer vendored mpmath from RH_PRO_PACKAGE for exact reproducibility
VENDOR_DIR = Path('/tmp/rh_eval/pro/RH_PRO_PACKAGE/vendor')
if VENDOR_DIR.exists() and str(VENDOR_DIR) not in sys.path:
    sys.path.insert(0, str(VENDOR_DIR))

import mpmath as mp

iv = mp.iv


def bernoulli_numbers(n):
    out = [Fraction(1)]
    from math import comb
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


def upper_rational(x, digits):
    H = 10 ** digits
    return Fraction(dyadic_ceil(x._mpi_[1], H), H)


def lower_rational(x, digits):
    H = 10 ** digits
    return Fraction(dyadic_floor(x._mpi_[0], H), H)


def digest(x, terms, shift, Bs):
    """Certified Euler-Maclaurin intervals for psi_0(x) and psi_0'(x)."""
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


def components_odd(c, q, Z, theta_L, terms=48, shift=160, tail_terms=70):
    from math import isqrt
    alpha = iv.mpf(3) / 4
    L = iv.ln(c)
    omega = 2 * iv.pi / L
    chi = (lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0) if q == 4 else (
        lambda n: 1 if n % 3 == 1 else -1 if n % 3 == 2 else 0
    )
    pr = []
    for p in range(2, c):
        if all(p % d for d in range(2, isqrt(p) + 1)):
            n, k = p, 1
            while n < c:
                if chi(p):
                    pr.append((n, iv.ln(n), chi(p) ** k * iv.ln(p) / iv.sqrt(n)))
                n *= p
                k += 1

    # Certified Schur bound B for ||P_chi||
    theta = rat(Fraction(theta_L)) / L
    candidates = []
    for k in sorted({1, c} | {n for n, _, _ in pr}):
        t = iv.ln(k) - L / 2
        total = iv.mpf(0)
        for n, y, W in pr:
            if k * n <= c:
                total += abs(W) * (iv.exp(theta * (t + y)) + iv.exp(-theta * (t + y))) / 2
            if k >= n:
                total += abs(W) * (iv.exp(theta * (t - y)) + iv.exp(-theta * (t - y))) / 2
        denom = (iv.exp(theta * t) + iv.exp(-theta * t)) / 2
        candidates.append(total / denom)
    B_exact = max(upper_rational(x, 30) for x in candidates)
    B = rat(B_exact)
    assert all(x <= B for x in candidates)

    # Certified operator norm bound for ||G^{odd}|| <= pi / (2 * (1 - exp(-3*L/2)))
    G_bound_iv = iv.pi / (2 * (1 - iv.exp(-iv.mpf(3) * L / 2)))
    G_bound_exact = upper_rational(G_bound_iv, 30)
    G_bound = rat(G_bound_exact)
    assert G_bound_iv <= G_bound

    B_odd_exact = B_exact + G_bound_exact
    B_odd = rat(B_odd_exact)

    Bs = bernoulli_numbers(2 * terms)
    es = [iv.exp(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = iv.exp(-dlast * L)
    rem1 = elast / dlast / (1 - iv.exp(-2 * L))
    rem2 = elast * (L / dlast + 1 / dlast ** 2) / (1 - iv.exp(-2 * L))

    # Index 0 unused (dummy); odd modes are n = 1, 2, ..., Z
    h = [iv.mpf(0)]
    aa = [iv.mpf(0)]
    diagonal_odd = [iv.mpf(0)]
    for n in range(1, Z + 1):
        b = omega * n
        dg, tg = digest(iv.mpc(alpha, b / 2), terms, shift, Bs)
        t1 = t2 = iv.mpc(0)
        for k, e in enumerate(es):
            d = iv.mpc(2 * (alpha + k), -b)
            t1 += e / d
            t2 += e * (L / d + 1 / d ** 2)
        t1 += iv.mpc(iv.mpf([-1, 1]) * rem1, iv.mpf([-1, 1]) * rem1)
        t2 += iv.mpc(iv.mpf([-1, 1]) * rem2, iv.mpf([-1, 1]) * rem2)
        hn = iv.ln(iv.mpf(q) / iv.pi) + dg.real
        an = dg.imag / 2 - t1.imag + sum(W * iv.sin(b * y) for _, y, W in pr)
        # Q(n, n)
        qnn = hn + 2 * t1.real + (tg.real / 2 - 2 * t2.real) / L
        qnn += sum(-2 * W * (1 - y / L) * iv.cos(b * y) for _, y, W in pr)
        # Odd diagonal is Q(n, n) - Q(n, -n) = Q(n, n) - A_n / (pi * n)
        dn_odd = qnn - an / (iv.pi * n)
        h.append(hn)
        aa.append(an)
        diagonal_odd.append(dn_odd)

    return L, pr, h, aa, diagonal_odd, B, B_exact, G_bound, G_bound_exact, B_odd, B_odd_exact


def entry_odd(m, n, aa, diag_odd):
    """Matrix entry Q^{odd}_{mn} for 1 <= m, n."""
    if n == m:
        return diag_odd[n]
    if n < m:
        m, n = n, m
    # Q(n, m) - Q(n, -m) = (2 / pi) * (m * A_n - n * A_m) / (n^2 - m^2)
    return (iv.mpf(2) / iv.pi) * (m * aa[n] - n * aa[m]) / (n * n - m * m)


def ldl_count(A, label):
    n = len(A)
    D = []
    L = [[iv.mpf(0) for _ in range(n)] for _ in range(n)]
    signs = []
    for k in range(n):
        d = A[k][k] - sum(L[k][j] * L[k][j] * D[j] for j in range(k))
        if d > 0:
            signs.append(1)
        elif d < 0:
            signs.append(-1)
        else:
            raise ArithmeticError(f'{label}: undecided LDL pivot {k}: {d}')
        D.append(d)
        L[k][k] = iv.mpf(1)
        for i in range(k + 1, n):
            L[i][k] = (A[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))) / d
    print(label, 'negative pivots:', signs.count(-1), 'positive pivots:', signs.count(1), flush=True)
    return dict(negative=signs.count(-1), positive=signs.count(1), signs=signs)


def run(c, q, M, Z, J, theta_L, lower0, lower1=None, even_cert=None, out_path=None, dps=120, grid_digits=85):
    iv.dps = dps
    start = time.monotonic()

    (L, pr, h, aa, diag_odd,
     B, B_exact, G_bound, G_bound_exact,
     B_odd, B_odd_exact) = components_odd(c, q, Z + 1, theta_L)
    print(f'[c={c}] interval odd components ready in {time.monotonic() - start:.1f}s', flush=True)

    beta_odd = h[M + 1] - B_odd
    betaZ_odd = h[Z + 1] - B_odd
    assert beta_odd > 0 and betaZ_odd > 0, f'beta_odd={beta_odd}, betaZ_odd={betaZ_odd}'

    # Finite odd block A_odd (M x M, indices 1..M)
    A = [[entry_odd(m, n, aa, diag_odd) for n in range(1, M + 1)] for m in range(1, M + 1)]

    # Exact integer prefix Gram product for M < n <= Z
    H = 10 ** grid_digits
    X = [[0] * (Z - M) for _ in range(M)]
    max_error_units = 0
    for n in range(M + 1, Z + 1):
        denom = iv.sqrt(h[n] - B_odd)
        for m in range(1, M + 1):
            x = entry_odd(m, n, aa, diag_odd) / denom
            lo = dyadic_floor(x._mpi_[0], H)
            hi = dyadic_ceil(x._mpi_[1], H)
            mid = (lo + hi) // 2
            error = max(mid - lo, hi - mid)
            max_error_units = max(max_error_units, error)
            X[m - 1][n - M - 1] = mid
    assert max_error_units <= 2, ('increase precision', max_error_units)

    normX = iv.sqrt(sum(x * x for row in X for x in row)) / H
    errX = iv.mpf(max_error_units) / H * iv.sqrt(M * (Z - M))
    gamma = upper_rational(2 * normX * errX + errX ** 2, grid_digits)

    K = [[iv.mpf(0) for _ in range(M)] for _ in range(M)]
    for m in range(M):
        for n in range(m, M):
            s = sum(x * y for x, y in zip(X[m], X[n]))
            K[m][n] = K[n][m] = iv.mpf(s) / (H * H)
        K[m][m] += rat(gamma)
    print(f'[c={c}] exact integer prefix Gram ready in {time.monotonic() - start:.1f}s', flush=True)

    # Analytic geometric-series tail upper bound for n > Z
    C0 = iv.pi / 4 + sum(abs(W) for _, _, W in pr)
    r = iv.mpf(M) / Z
    P_odd = iv.mpf(8) / (iv.pi ** 2 * (1 - r * r) * betaZ_odd)
    for j in range(J):
        u = [(iv.mpf(m) / M) ** (2 * j + 1) for m in range(1, M + 1)]
        v = [((iv.mpf(m) / M) ** (2 * j)) * aa[m] for m in range(1, M + 1)]
        cu = P_odd * C0 * C0 * (r ** (2 * j + 2)) / (Z * (2 * j + 3))
        cv = P_odd * (r ** (2 * j)) / (Z * (2 * j + 1))
        for m in range(M):
            for n in range(m, M):
                K[m][n] += cu * u[m] * u[n] + cv * v[m] * v[n]
                K[n][m] = K[m][n]

    rem = (P_odd * M * C0 * C0 / Z) * (r ** (2 * J)) / (1 - r * r) * (
        (r * r) / iv.mpf(2 * J + 3) + 1 / iv.mpf(2 * J + 1)
    )
    for m in range(M):
        K[m][m] += rem

    s0 = rat(Fraction(lower0))
    assert s0 < beta_odd
    alpha0 = beta_odd / (beta_odd - s0) if s0 > 0 else iv.mpf(1)
    L0 = [[A[m][n] - alpha0 * K[m][n] - (s0 if m == n else 0) for n in range(M)] for m in range(M)]
    count0 = ldl_count(L0, f'c={c} odd lower lambda0={lower0}')
    assert count0['negative'] == 0

    count1 = None
    if lower1 is not None:
        t1 = rat(Fraction(lower1))
        assert 0 < t1 < beta_odd
        alpha1 = beta_odd / (beta_odd - t1)
        L1 = [[A[m][n] - alpha1 * K[m][n] - (t1 if m == n else 0) for n in range(M)] for m in range(M)]
        count1 = ldl_count(L1, f'c={c} odd lower lambda1={lower1}')
        assert count1['negative'] <= 1

    # Compare against even-sector certificate if provided
    global_comparison = None
    if even_cert is not None:
        ec = json.loads(Path(even_cert).read_text())
        E_even_upper = Fraction(ec['trial_energy'][1])
        s0_frac = Fraction(lower0)
        assert s0_frac > E_even_upper, f's_odd ({s0_frac}) <= E_even_upper ({E_even_upper})'
        ratio = s0 / rat(E_even_upper)
        global_comparison = dict(
            even_certificate_file=Path(even_cert).name,
            even_trial_energy_upper=str(E_even_upper),
            even_lower_lambda0=ec['lower_lambda0'],
            even_lower_lambda1=ec['lower_lambda1'],
            odd_lower_lambda0=lower0,
            strictly_greater_than_even_trial_energy=True,
            ratio_odd_lower_to_even_energy_upper=outer(ratio, 12),
            conclusion=(
                f'Global minimum of full Q_{c} on L^2(-a, a) is simple, strictly positive, '
                f'and lies in the even sector (lambda_0^odd >= {lower0} > E_even(w_{c})).'
            ),
        )

    result = dict(
        status='PASS',
        arithmetic='mpmath.iv plus exact integer Gram product',
        sector='full infinite-dimensional odd sector L^2_odd(-a, a)',
        c=c, q=q, M=M, Z=Z, J=J, theta_L=theta_L, dps=dps, grid_digits=grid_digits,
        B_prime_exact=str(B_exact),
        G_odd_norm_bound_exact=str(G_bound_exact),
        B_odd_total_exact=str(B_odd_exact),
        beta_odd=outer(beta_odd),
        beta_Z_odd=outer(betaZ_odd),
        integer_prefix_error_bound=str(gamma),
        tail_remainder_I=outer(rem, 70),
        lower_lambda0_odd=lower0,
        lower_lambda1_odd=lower1,
        inertia_at_lower0_odd=count0,
        inertia_at_lower1_odd=count1,
        global_minimum_certification=global_comparison,
        seconds=time.monotonic() - start,
    )

    if out_path:
        Path(out_path).write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2), flush=True)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--c', type=int, required=True)
    ap.add_argument('--q', type=int, default=4)
    ap.add_argument('--M', type=int, required=True)
    ap.add_argument('--Z', type=int, required=True)
    ap.add_argument('--J', type=int, default=24)
    ap.add_argument('--theta-L', required=True)
    ap.add_argument('--lower0', required=True)
    ap.add_argument('--lower1', default=None)
    ap.add_argument('--even-cert', default=None)
    ap.add_argument('--out', required=True)
    ap.add_argument('--dps', type=int, default=120)
    ap.add_argument('--grid-digits', type=int, default=85)
    args = ap.parse_args()
    run(
        c=args.c, q=args.q, M=args.M, Z=args.Z, J=args.J,
        theta_L=args.theta_L, lower0=args.lower0, lower1=args.lower1,
        even_cert=args.even_cert, out_path=args.out,
        dps=args.dps, grid_digits=args.grid_digits,
    )
