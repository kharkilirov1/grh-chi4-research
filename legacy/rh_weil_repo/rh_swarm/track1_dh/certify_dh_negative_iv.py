"""Outward interval certificate (mpmath.iv) for negative witnesses of Q_c^DH.

No numerical eigensolver is trusted. A finite cosine sum w(x) = sum_{m=0}^M w_m e_m(x)
with exact rational coefficients w_m is an exact element of L^2_even([0, L]) subset L^2([0, L]),
so <Q_c^DH w, w> = w^T A_M w requires NO operator tail bound.
All transcendental functions (digamma, trigamma, exp-tail, log, sin, cos, kappa, Lambda_DH)
are enclosed using mpmath.iv with explicit Euler--Maclaurin and geometric remainder bounds.
"""
import sys
sys.path.insert(0, '/tmp/rh_eval/pro/RH_PRO_PACKAGE/vendor')

from fractions import Fraction
from math import comb
from pathlib import Path
import argparse
import hashlib
import json
import time
import mpmath as mp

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


def outer(x, digits=45):
    H = 10 ** digits
    return [str(Fraction(dyadic_floor(x._mpi_[0], H), H)),
            str(Fraction(dyadic_ceil(x._mpi_[1], H), H))]


def digest_iv(x, terms, shift, Bs):
    """psi_0 and psi_1 via argument shift + Euler--Maclaurin with explicit remainders."""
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
    """Compute kappa and Lambda_DH(n) for 1 <= n <= N_max in outward intervals."""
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


def build_even_matrix_iv(c_frac, M, terms=48, shift=160, tail_terms=70):
    """Build exact interval enclosure of the (M+1)x(M+1) even-sector matrix A_M(c)."""
    c = rat(c_frac)
    L = iv.ln(c)
    omega = 2 * iv.pi / L
    q = iv.mpf(5)
    alpha = iv.mpf(3) / 4

    # Integers 2 <= n < c_frac
    N_int = (c_frac.numerator - 1) // c_frac.denominator
    kappa, Lam = compute_lambda_dh_iv(N_int)
    pr = []
    for n in range(2, N_int + 1):
        if n % 5 != 0:
            pr.append((n, iv.ln(n), Lam[n] / iv.sqrt(n)))

    Bs = bernoulli_numbers(2 * terms)
    es = [iv.exp(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = iv.exp(-dlast * L)
    rem1 = elast / dlast / (1 - iv.exp(-2 * L))
    rem2 = elast * (L / dlast + 1 / dlast ** 2) / (1 - iv.exp(-2 * L))

    aa = []
    diag = []
    for n in range(M + 1):
        b = omega * n
        dg, tg = digest_iv(iv.mpc(alpha, b / 2), terms, shift, Bs)
        t1 = t2 = iv.mpc(0)
        for k, e in enumerate(es):
            d = iv.mpc(2 * (alpha + k), -b)
            t1 += e / d
            t2 += e * (L / d + 1 / d ** 2)
        t1 += iv.mpc(iv.mpf([-1, 1]) * rem1, iv.mpf([-1, 1]) * rem1)
        t2 += iv.mpc(iv.mpf([-1, 1]) * rem2, iv.mpf([-1, 1]) * rem2)
        hn = iv.ln(q / iv.pi) + dg.real
        an = dg.imag / 2 - t1.imag + sum(W * iv.sin(b * y) for _, y, W in pr)
        dn = hn + 2 * t1.real + (tg.real / 2 - 2 * t2.real) / L
        dn += sum(-2 * W * (1 - y / L) * iv.cos(b * y) for _, y, W in pr)
        if n > 0:
            dn += an / (iv.pi * n)
        aa.append(an)
        diag.append(dn)

    A = [[iv.mpf(0)] * (M + 1) for _ in range(M + 1)]
    for m in range(M + 1):
        A[m][m] = diag[m]
        for n in range(m + 1, M + 1):
            scale = iv.sqrt(2) if m == 0 else iv.mpf(2)
            val = scale / iv.pi * (n * aa[n] - m * aa[m]) / (n * n - m * m)
            A[m][n] = A[n][m] = val
    return A, kappa, pr


def search_rational_witness(c_frac, M_search, witness_digits=50, search_dps=80):
    """Heuristic search (mpmath float) for a rational cosine vector w with w^T A w < 0.
    The resulting rational vector is NOT trusted; it is certified afterwards in mpmath.iv.
    """
    mp.mp.dps = search_dps
    c = mp.mpf(c_frac.numerator) / c_frac.denominator
    L = mp.log(c)
    omega = 2 * mp.pi / L
    q = mp.mpf(5)
    alpha = mp.mpf(3) / 4
    N_int = (c_frac.numerator - 1) // c_frac.denominator

    kappa = (mp.sqrt(10 - 2 * mp.sqrt(5)) - 2) / (mp.sqrt(5) - 1)
    a = [mp.mpf(0)] * (N_int + 1)
    for n in range(1, N_int + 1):
        a[n] = [mp.mpf(0), mp.mpf(1), kappa, -kappa, mp.mpf(-1)][n % 5]
    Lam = [mp.mpf(0)] * (N_int + 1)
    for n in range(2, N_int + 1):
        if n % 5 == 0:
            continue
        s = a[n] * mp.log(n)
        for d in range(2, n):
            if n % d == 0:
                s -= a[d] * Lam[n // d]
        Lam[n] = s
    ns = [n for n in range(2, N_int + 1) if n % 5 != 0]
    ys = [mp.log(n) for n in ns]
    Ws = [Lam[n] / mp.sqrt(n) for n in ns]
    ds = [2 * (alpha + j) for j in range(70)]
    es = [mp.exp(-d * L) for d in ds]

    aa = [mp.mpf(0)] * (M_search + 1)
    diag = [mp.mpf(0)] * (M_search + 1)
    for n in range(M_search + 1):
        b = omega * n
        z = mp.mpc(alpha, b / 2)
        dg = mp.digamma(z)
        tg = mp.psi(1, z)
        t1 = sum(es[j] / (ds[j] - 1j * b) for j in range(len(ds)))
        t2 = sum(es[j] * (L / (ds[j] - 1j * b) + 1 / (ds[j] - 1j * b) ** 2) for j in range(len(ds)))
        hn = mp.log(q / mp.pi) + mp.re(dg)
        an = mp.im(dg) / 2 - mp.im(t1) + sum(Ws[k] * mp.sin(b * ys[k]) for k in range(len(ns)))
        dn = hn + 2 * mp.re(t1) + (mp.re(tg) / 2 - 2 * mp.re(t2)) / L
        dn += sum(-2 * Ws[k] * (1 - ys[k] / L) * mp.cos(b * ys[k]) for k in range(len(ns)))
        if n > 0:
            dn += an / (mp.pi * n)
        aa[n] = an
        diag[n] = dn

    A = [[mp.mpf(0)] * (M_search + 1) for _ in range(M_search + 1)]
    for m in range(M_search + 1):
        A[m][m] = diag[m]
        for n in range(m + 1, M_search + 1):
            scale = mp.sqrt(2) if m == 0 else mp.mpf(2)
            A[m][n] = A[n][m] = scale / mp.pi * (n * aa[n] - m * aa[m]) / (n * n - m * m)

    # LDL to find first negative pivot k and solve L^T w = e_k
    n_dim = M_search + 1
    D = [mp.mpf(0)] * n_dim
    Lm = [[mp.mpf(0)] * n_dim for _ in range(n_dim)]
    neg_k = None
    for k in range(n_dim):
        d = A[k][k] - sum(Lm[k][j] * Lm[k][j] * D[j] for j in range(k))
        D[k] = d
        if d < 0:
            neg_k = k
            break
        Lm[k][k] = mp.mpf(1)
        for i in range(k + 1, n_dim):
            Lm[i][k] = (A[i][k] - sum(Lm[i][j] * Lm[k][j] * D[j] for j in range(k))) / d
    if neg_k is None:
        raise RuntimeError(f"No negative pivot found for c={c_frac} up to M={M_search}")

    w = [mp.mpf(0)] * (neg_k + 1)
    w[neg_k] = mp.mpf(1)
    for i in range(neg_k - 1, -1, -1):
        w[i] = -sum(Lm[j][i] * w[j] for j in range(i + 1, neg_k + 1))

    # Normalize by max abs entry and round to exact decimal fractions
    mx = max(abs(x) for x in w)
    H = 10 ** witness_digits
    w_rat = []
    for x in w:
        scaled = int(mp.nint((x / mx) * H))
        w_rat.append(f"{scaled}/{H}")
    return neg_k, w_rat


def certify_witness(c_str, M_search, witness_digits, dps, out_prefix):
    start = time.monotonic()
    c_frac = Fraction(c_str)
    M_used, w_strs = search_rational_witness(c_frac, M_search, witness_digits=witness_digits)
    witness_path = Path(f"{out_prefix}_witness.json")
    witness_payload = {
        "c": str(c_frac),
        "M": M_used,
        "sector": "even",
        "basis": "e_m(x) = t_m / sqrt(L) * cos(2*pi*m*x/L), t_0=1, t_m=sqrt(2) (m>=1)",
        "w_rational": w_strs,
    }
    witness_path.write_text(json.dumps(witness_payload, indent=2))
    witness_sha256 = hashlib.sha256(witness_path.read_bytes()).hexdigest()

    # Rigorous interval verification
    iv.dps = dps
    A, kappa, pr = build_even_matrix_iv(c_frac, M_used)
    w = [rat(Fraction(s)) for s in w_strs]
    norm2 = sum(x * x for x in w)
    # Quadratic form w^T A w
    quad = iv.mpf(0)
    for m in range(M_used + 1):
        quad += A[m][m] * w[m] * w[m]
        for n in range(m + 1, M_used + 1):
            quad += 2 * A[m][n] * w[m] * w[n]
    rayleigh = quad / norm2

    assert norm2 > 0, f"Norm squared not strictly positive: {norm2}"
    assert quad < 0, f"Quadratic form NOT strictly negative: {quad}"
    assert rayleigh < 0, f"Rayleigh quotient NOT strictly negative: {rayleigh}"

    a_val = iv.ln(rat(c_frac)) / 2
    cert = {
        "status": "PASS",
        "arithmetic": f"mpmath.iv (dps={dps}, Euler-Maclaurin digamma/trigamma with explicit remainders)",
        "c": str(c_frac),
        "c_decimal": float(c_frac),
        "a_half_log_c": outer(a_val, 30),
        "sector": "even",
        "M": M_used,
        "num_modes": M_used + 1,
        "num_arithmetic_terms": len(pr),
        "kappa": outer(kappa, 40),
        "witness_file": witness_path.name,
        "witness_sha256": witness_sha256,
        "w_norm_squared": outer(norm2, 40),
        "quadratic_form_wTAw": outer(quad, 50),
        "rayleigh_quotient": outer(rayleigh, 50),
        "scope": "Unconditional negative witness in full infinite-dimensional L^2([-a,a]); finite cosine sum w has exact energy w^T A_M w < 0 (no tail bound required); proves c_DH^natural < c.",
        "seconds": round(time.monotonic() - start, 3),
    }
    cert_path = Path(f"{out_prefix}_certificate_iv.json")
    cert_path.write_text(json.dumps(cert, indent=2))
    print(f"PASS c={c_frac} (M={M_used}): Rayleigh in [{float(Fraction(cert['rayleigh_quotient'][0])):.6e}, {float(Fraction(cert['rayleigh_quotient'][1])):.6e}] ({cert['seconds']}s)", flush=True)
    return cert


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", default="613/20")
    ap.add_argument("--M-search", type=int, default=140)
    ap.add_argument("--witness-digits", type=int, default=50)
    ap.add_argument("--dps", type=int, default=120)
    ap.add_argument("--out-prefix", default="dh_neg_c30_65")
    args = ap.parse_args()
    certify_witness(args.c, args.M_search, args.witness_digits, args.dps, args.out_prefix)
