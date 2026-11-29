"""Singular values ("angles") of the semilocal compression Gamma_t = (1-P_{1/t}) U_S P_t
for L(s, chi_4), following the construction in the GPT note (chi4_H2_localization.tex).

Gamma_t is unitarily equivalent to the Hankel operator H(phi_t) = P_- M_phi P_+ with
    phi_t(xi) = t^{2 i xi} u_inf(xi) prod_{p in S} u_p(xi),
    u_inf(xi) = (4/pi)^{-i xi} Gamma(3/4 - i xi/2)/Gamma(3/4 + i xi/2),
    u_p(xi)   = (1 - a_p e^{-i l_p xi})/(1 - a_p e^{i l_p xi}),  a_p = chi(p) p^{-1/2}, l_p = log p.
Via the Cayley map xi = cot(theta/2) the Hankel matrix is H_{jk} = a_{j+k+1} with
    a_n = (1/2pi) int_0^{2pi} phi(cot(theta/2)) e^{i n theta} d theta.
The integral is split: inner part in theta (|xi| <= xi1), outer parts in xi (xi1 <= |xi| <= XI),
and the tails |xi| > XI by the first-order integration-by-parts endpoint term.
Type-1 NUFFT evaluates all a_n at once.
"""
import sys
import json
import numpy as np
from scipy.special import loggamma, digamma
from scipy.linalg import svdvals
import finufft


def odd_primes(c):
    s = np.ones(int(c) + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(c ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [p for p in range(3, int(c) + 1) if s[p]]


def chi4(p):
    return 1 if p % 4 == 1 else -1


def log_phi(xi, t, primes, signs):
    lp = 2j * xi * np.log(t) - 1j * xi * np.log(4 / np.pi)
    lp = lp + loggamma(0.75 - 0.5j * xi) - loggamma(0.75 + 0.5j * xi)
    for p, s in zip(primes, signs):
        a = s / np.sqrt(p)
        l = np.log(p)
        lp = lp + np.log1p(-a * np.exp(-1j * l * xi)) - np.log1p(-a * np.exp(1j * l * xi))
    return lp


def dphase(xi, t, primes, signs):
    """d/dxi arg phi (exact formula)."""
    d = 2 * np.log(t) - np.log(4 / np.pi) - np.real(digamma(0.75 + 0.5j * xi))
    for p, s in zip(primes, signs):
        a = s / np.sqrt(p)
        l = np.log(p)
        e = np.exp(1j * l * xi)
        # arg(1 - a e^{-ilx}) - arg(1 - a e^{ilx}) ; derivative of -2*arg(1 - a e^{ilx})
        d = d - 2 * np.imag(-1j * l * a * e / (1 - a * e))
    return d


def simpson_weights(n, h):
    assert n % 2 == 1
    w = np.ones(n)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    return w * h / 3


def hankel_coeffs(t, primes, signs, nmax, xi1=30.0, XI=1.0e4, kappa=0.08):
    # resolution from max |dPhi/dtheta| on the inner part and |dPhi/dxi| on the outer part
    xs = np.linspace(-xi1, xi1, 200001)
    dmax_in = np.max(np.abs(dphase(xs, t, primes, signs)) * (1 + xs ** 2) / 2) + nmax
    th1 = 2 * np.arctan(1 / xi1)
    L_in = 2 * np.pi - 2 * th1
    m_in = int(L_in * dmax_in / kappa) | 1
    th = np.linspace(th1, 2 * np.pi - th1, m_in)
    w_in = simpson_weights(m_in, th[1] - th[0]) / (2 * np.pi)
    xi_in = 1 / np.tan(th / 2)
    c_in = w_in * np.exp(log_phi(xi_in, t, primes, signs))

    xo = np.linspace(xi1, XI, 400001)
    dmax_out = np.max(np.abs(dphase(xo, t, primes, signs))) + 2 * nmax / (1 + xi1 ** 2)
    dmax_out = max(dmax_out, np.max(np.abs(dphase(-xo, t, primes, signs))) + 2 * nmax / (1 + xi1 ** 2))
    m_out = int((XI - xi1) * dmax_out / kappa) | 1
    xr = np.linspace(xi1, XI, m_out)
    w_out = simpson_weights(m_out, xr[1] - xr[0]) / np.pi / (1 + xr ** 2)
    th_r = 2 * np.arctan(1 / xr)
    th_l = 2 * np.pi - th_r
    c_r = w_out * np.exp(log_phi(xr, t, primes, signs))
    c_l = w_out * np.exp(log_phi(-xr, t, primes, signs))

    # tails: int_XI^inf F dxi ~ -F(XI)/(i Phi'(XI)); int_-inf^-XI F dxi ~ +F(-XI)/(i Phi'(-XI))
    FR = np.exp(log_phi(np.array([XI]), t, primes, signs))[0] / np.pi / (1 + XI ** 2)
    FL = np.exp(log_phi(np.array([-XI]), t, primes, signs))[0] / np.pi / (1 + XI ** 2)
    dR = dphase(np.array([XI]), t, primes, signs)[0]
    dL = dphase(np.array([-XI]), t, primes, signs)[0]
    tail_r = -FR / (1j * dR)
    tail_l = FL / (1j * dL)

    x = np.concatenate([th, th_r, th_l, [2 * np.arctan(1 / XI), 2 * np.pi - 2 * np.arctan(1 / XI)]])
    cc = np.concatenate([c_in, c_r, c_l, [tail_r, tail_l]]).astype(np.complex128)
    nm = 2 * nmax + 4
    f = finufft.nufft1d1(x, cc, nm, isign=1, eps=1e-13)
    ks = np.arange(-nm // 2, nm // 2)
    a = {int(k): f[i] for i, k in enumerate(ks) if 1 <= k <= nmax}
    info = dict(m_in=m_in, m_out=m_out, dmax_in=float(dmax_in), dmax_out=float(dmax_out),
                tail=float(abs(tail_r) + abs(tail_l)))
    return np.array([a[k] for k in range(1, nmax + 1)]), info


def angles(t, primes, signs, N, **kw):
    a, info = hankel_coeffs(t, primes, signs, 2 * N, **kw)
    j = np.arange(N)
    H = a[j[:, None] + j[None, :]]  # a_{j+k+1} stored at index j+k
    return np.sort(svdvals(H))[::-1], info


def sine_kernel_svals(t, q=4, M=None):
    if M is None:
        M = max(200, int(6 * t * t))
    x, w = np.polynomial.legendre.leggauss(M)
    u = (x + 1) * t / 2
    w = w * t / 2
    K = (2 / np.sqrt(q)) * np.sin(2 * np.pi * np.outer(u, u) / q)
    sw = np.sqrt(w)
    return np.sort(svdvals(sw[:, None] * K * sw[None, :]))[::-1]


def count(sv, taus):
    return {f"{tau:.0e}": int(np.sum(sv > tau)) for tau in taus}


if __name__ == "__main__":
    mode = sys.argv[1]
    taus = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    if mode == "calib":
        for t in (2.0, 2.0 * np.sqrt(14)):
            N = int(sys.argv[2]) if len(sys.argv) > 2 else 200
            sv_h, info = angles(t, [], [], N)
            sv_s = sine_kernel_svals(t)
            k = 12
            print(f"t={t:.4f}  info={info}")
            print("  hankel :", np.array2string(sv_h[:k], precision=10))
            print("  sine   :", np.array2string(sv_s[:k], precision=10))
            print("  counts hankel", count(sv_h, taus), " sine", count(sv_s, taus))
    elif mode == "euler":
        c = float(sys.argv[2]); t = float(sys.argv[3]); N = int(sys.argv[4])
        variant = sys.argv[5] if len(sys.argv) > 5 else "chi4"
        P = odd_primes(c)
        if variant == "chi4":
            sg = [chi4(p) for p in P]
        elif variant == "plus":
            sg = [1 for p in P]
        elif variant.startswith("rand"):
            rng = np.random.default_rng(int(variant[4:] or 0))
            sg = list(rng.choice([-1, 1], size=len(P)))
        sv, info = angles(t, P, sg, N)
        out = dict(c=c, t=t, N=N, variant=variant, nprimes=len(P), info=info,
                   counts=count(sv, taus), top=[float(x) for x in sv[:8]], last=float(sv[-1]))
        print(json.dumps(out))
