"""
Python interface to /home/antigravity/cert_engine/iv (C/GMP outward-rounded fixed-point interval engine).
Converts mpmath.iv matrices/vectors to scaled integers (floor/ceil at 2^P), invokes ./iv via subprocess,
and converts outputs back to rigorous mp.iv intervals.
"""

import os
import subprocess
import tempfile
import mpmath as mp

IV_BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "iv")


def _tuple_to_scaled_floor(t, P):
    """Exact floor(val * 2^P) from 4-tuple (sign, man, exp, bc)."""
    sign, man, exp, _ = t
    if man == 0:
        return 0
    val = -man if sign else man
    shift = exp + P
    if shift >= 0:
        return val << shift
    rshift = -shift
    return val >> rshift  # Python >> on ints is exact floor division by 2^rshift


def _tuple_to_scaled_ceil(t, P):
    """Exact ceil(val * 2^P) from 4-tuple (sign, man, exp, bc)."""
    sign, man, exp, _ = t
    if man == 0:
        return 0
    val = -man if sign else man
    shift = exp + P
    if shift >= 0:
        return val << shift
    rshift = -shift
    # ceil(val / 2^rshift) = -((-val) >> rshift)
    return -((-val) >> rshift)


def mpf_to_scaled_floor(m, P):
    return _tuple_to_scaled_floor(m._mpf_, P)


def mpf_to_scaled_ceil(m, P):
    return _tuple_to_scaled_ceil(m._mpf_, P)


def iv_to_scaled_pair(x_iv, P):
    """Convert mp.iv.mpf interval x_iv to outward-rounded integer pair (lo, hi) scaled by 2^P."""
    if hasattr(x_iv, "_mpi_"):
        return _tuple_to_scaled_floor(x_iv._mpi_[0], P), _tuple_to_scaled_ceil(x_iv._mpi_[1], P)
    return mpf_to_scaled_floor(mp.mpf(x_iv.a), P), mpf_to_scaled_ceil(mp.mpf(x_iv.b), P)


def scaled_pair_to_iv(lo_int, hi_int, P):
    """Convert integer pair (lo_int, hi_int) representing [lo_int * 2^-P, hi_int * 2^-P] to rigorous mp.iv.mpf."""
    # mp.iv.mpf([lo_int, hi_int]) uses outward rounding in mpmath's iv context when converting ints,
    # and dividing by exact power of 2 (ldexp) is exact or outward rounded.
    # Let's construct via mp.iv.mpf(lo_int) / (2^P) or ldexp:
    lo_iv = mp.iv.ldexp(mp.iv.mpf(lo_int), -P)
    hi_iv = mp.iv.ldexp(mp.iv.mpf(hi_int), -P)
    return mp.iv.mpf([lo_iv.a, hi_iv.b])


def run_iv_engine(A_iv, P, mode=0, v_iv=None, scratch_dir=None, keep_file=False):
    """
    Run the C interval engine on square matrix A_iv (list of lists of mp.iv.mpf).
    mode:
      0 -> Cholesky + Linv + frob_sq
      1 -> Cholesky + Linv + frob_sq + proj_frob_sq (requires v_iv of length N in original coords)
      2 -> Rayleigh quotient of v_iv on A_iv (requires v_iv of length N in original coords)
      3 -> mode 1 + dump L_rev and Linv_rev
    Returns dict of results as rigorous mp.iv.mpf intervals.
    """
    N = len(A_iv)
    if mode in (1, 2, 3) and (v_iv is None or len(v_iv) != N):
        raise ValueError("v_iv of length N is required for mode 1, 2, 3")

    if scratch_dir is not None:
        os.makedirs(scratch_dir, exist_ok=True)
    fd, path = tempfile.mkstemp(prefix="iv_mat_", suffix=".txt", dir=scratch_dir)
    try:
        with os.fdopen(fd, "w") as f:
            f.write(f"{N} {P} {mode}\n")
            for i in range(N):
                row = A_iv[i]
                parts = []
                for j in range(N):
                    lo, hi = iv_to_scaled_pair(row[j], P)
                    parts.append(f"{lo} {hi}")
                f.write(" ".join(parts) + "\n")
            if mode in (1, 2, 3):
                parts = []
                for i in range(N):
                    lo, hi = iv_to_scaled_pair(v_iv[i], P)
                    parts.append(f"{lo} {hi}")
                f.write(" ".join(parts) + "\n")

        proc = subprocess.run([IV_BIN, path], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"iv engine failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}")

        lines = proc.stdout.strip().splitlines()
        if not lines or lines[0] != "STATUS OK":
            raise RuntimeError(f"iv engine error: {proc.stdout}\n{proc.stderr}")

        res = {}
        section = None
        L_rev = None
        Linv_rev = None
        for line in lines[1:]:
            if line == "L_rev":
                section = "L_rev"
                L_rev = [[mp.iv.mpf(0)] * N for _ in range(N)]
                continue
            elif line == "Linv_rev":
                section = "Linv_rev"
                Linv_rev = [[mp.iv.mpf(0)] * N for _ in range(N)]
                continue

            toks = line.split()
            if section is None:
                key = toks[0]
                lo_i, hi_i = int(toks[1]), int(toks[2])
                res[key] = scaled_pair_to_iv(lo_i, hi_i, P)
            elif section == "L_rev":
                i, j = int(toks[0]), int(toks[1])
                L_rev[i][j] = scaled_pair_to_iv(int(toks[2]), int(toks[3]), P)
            elif section == "Linv_rev":
                i, j = int(toks[0]), int(toks[1])
                Linv_rev[i][j] = scaled_pair_to_iv(int(toks[2]), int(toks[3]), P)

        if L_rev is not None:
            res["L_rev"] = L_rev
        if Linv_rev is not None:
            res["Linv_rev"] = Linv_rev
        return res
    finally:
        if not keep_file and os.path.exists(path):
            os.remove(path)


def run_qred_c_engine(
    Q_unred_iv,
    B_exact_iv,
    V_iv,
    M_gram_iv,
    inv_mu_iv,
    coeff_tay_iv,
    rem_diag_iv,
    P,
    v_iv=None,
    scratch_dir=None,
):
    """
    Use iv.c MODE 4 to perform outward-rounded rank-k Qred subtraction + reverse Cholesky.
      v_iv = None   -> has_v=0 (lam0 only)
      v_iv = 'auto' -> has_v=2 (C computes approximate ground vector + proj_frob_sq)
      v_iv = list   -> has_v=1 (uses provided vector for proj_frob_sq)
    """
    N = len(Q_unred_iv)
    K_exact = len(B_exact_iv[0]) if (N > 0 and B_exact_iv) else 0
    K_tay = len(V_iv[0]) if (N > 0 and V_iv) else 0
    if v_iv == "auto":
        has_v = 2
    elif v_iv is not None:
        has_v = 1
    else:
        has_v = 0

    if scratch_dir is not None:
        os.makedirs(scratch_dir, exist_ok=True)
    fd, path = tempfile.mkstemp(prefix="iv_qred_", suffix=".txt", dir=scratch_dir)
    try:
        with os.fdopen(fd, "w") as f:
            f.write(f"{N} {P} 4\n")
            for i in range(N):
                row = Q_unred_iv[i]
                f.write(" ".join(f"{lo} {hi}" for lo, hi in (iv_to_scaled_pair(x, P) for x in row)) + "\n")

            f.write(f"{has_v} {K_exact} {K_tay}\n")
            for s in (inv_mu_iv, coeff_tay_iv, rem_diag_iv):
                lo, hi = iv_to_scaled_pair(s, P)
                f.write(f"{lo} {hi}\n")

            for i in range(N):
                row = B_exact_iv[i]
                f.write(" ".join(f"{lo} {hi}" for lo, hi in (iv_to_scaled_pair(x, P) for x in row)) + "\n")

            for i in range(N):
                row = V_iv[i]
                f.write(" ".join(f"{lo} {hi}" for lo, hi in (iv_to_scaled_pair(x, P) for x in row)) + "\n")

            for i in range(K_tay):
                row = M_gram_iv[i]
                f.write(" ".join(f"{lo} {hi}" for lo, hi in (iv_to_scaled_pair(x, P) for x in row)) + "\n")

            if has_v == 1:
                f.write(" ".join(f"{lo} {hi}" for lo, hi in (iv_to_scaled_pair(x, P) for x in v_iv)) + "\n")

        proc = subprocess.run([IV_BIN, path], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"iv engine MODE 4 failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}")

        lines = proc.stdout.strip().splitlines()
        if not lines or lines[0] != "STATUS OK":
            raise RuntimeError(f"iv engine MODE 4 error: {proc.stdout}\n{proc.stderr}")

        res = {}
        for line in lines[1:]:
            toks = line.split()
            res[toks[0]] = scaled_pair_to_iv(int(toks[1]), int(toks[2]), P)
        return res
    finally:
        if os.path.exists(path):
            os.remove(path)

