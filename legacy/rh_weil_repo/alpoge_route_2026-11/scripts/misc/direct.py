"""Direct kernel route for the singular values of Gamma_t.

Gamma_t ~ P_t S M P_t on L^2[0,t], S = sine transform with kernel (2/sqrt q) sin(2 pi u v / q),
M = prod_p u_p(dilation generator) = sum_r c_r D_r  (r rational, D_r unitary dilation).
Kernel:  K(w,u) = (2/sqrt q) * sum_r c_r * r^{s/2} * sin(2 pi r^s w u / q),   s = +1 ("expand") or -1 ("shrink").
Usage: direct.py c t M eps rmax variant conv
"""
import sys, json, time
import numpy as np
import finufft
from scipy.linalg import svdvals


def odd_primes(c):
    out = []
    for n in range(3, int(c) + 1):
        if all(n % d for d in range(2, int(n ** 0.5) + 1)):
            out.append(n)
    return out


def signs_for(primes, variant):
    if variant == "chi4":
        return [1 if p % 4 == 1 else -1 for p in primes]
    if variant == "plus":
        return [1] * len(primes)
    if variant.startswith("rand"):
        rng = np.random.default_rng(int(variant[4:] or 0))
        return list(rng.choice([-1, 1], size=len(primes)))
    raise ValueError(variant)


def euler_terms(primes, sgns, eps):
    T = {(): 1.0}
    keys = {(): 0.0}
    T = {0.0: 1.0}
    for p, s in zip(primes, sgns):
        a = s / np.sqrt(p)
        l = np.log(p)
        fac = [(-1, -a)]
        k = 0
        while abs(a) ** k * (1 - a * a) >= eps:
            fac.append((k, a ** k * (1 - a * a)))
            k += 1
        new = {}
        for y, cf in T.items():
            for kk, f in fac:
                cc = cf * f
                if abs(cc) < eps:
                    continue
                yy = round(y + kk * l, 12)
                new[yy] = new.get(yy, 0.0) + cc
        T = new
    return T


def main():
    c, t, M, eps, rmax = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    variant = sys.argv[6]
    conv = sys.argv[7] if len(sys.argv) > 7 else "expand"
    q = 4.0
    t0 = time.time()
    primes = odd_primes(c)
    sg = signs_for(primes, variant)
    T = euler_terms(primes, sg, eps)
    sexp = 1.0 if conv == "expand" else -1.0
    ys = np.array(list(T.keys()))
    cs = np.array(list(T.values()))
    r = np.exp(sexp * ys)
    keep = r <= rmax
    l1_total = float(np.prod([1 + 2 / np.sqrt(p) for p in primes])) if primes else 1.0
    l1_kept = float(np.sum(np.abs(cs[keep])))
    rk, ck = r[keep], cs[keep]
    x, w = np.polynomial.legendre.leggauss(M)
    u = (x + 1) * t / 2
    w = w * t / 2
    prod = np.outer(u, u).ravel()
    src = 2 * np.pi * rk / q
    amp = (ck * np.sqrt(rk)).astype(np.complex128)
    f = finufft.nufft1d3(src, amp, prod, isign=1, eps=1e-12)
    K = (2 / np.sqrt(q)) * np.imag(f).reshape(M, M)
    sw = np.sqrt(w)
    A = sw[:, None] * K * sw[None, :]
    del K, f
    sv = svdvals(A, overwrite_a=True, check_finite=False)
    taus = [0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.01]
    out = {
        "c": c, "t": t, "M": M, "eps": eps, "rmax": rmax, "variant": variant, "conv": conv,
        "nprimes": len(primes), "nterms": int(keep.sum()), "rmax_used": float(rk.max()),
        "l1_total": l1_total, "l1_kept": l1_kept,
        "counts": {str(tau): int(np.sum(sv > tau)) for tau in taus},
        "top": [round(float(v), 6) for v in sv[:6]],
        "secs": round(time.time() - t0, 1),
    }
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
