"""
Weil quadratic form for L(s, chi_4) restricted to L^2(-a, a), 2a = log c.

Q(f) = sum over zeros rho=1/2+i*gamma of |F(gamma)|^2  (under GRH),  F(r) = int f(x) e^{irx} dx.
Explicit formula (q=4, chi_4 odd => gamma factor Gamma((s+1)/2)):
  Q(f) = kappa_a * g(0) + int_0^{2a} w(x) [g(0) - g_e(x)] dx
         - sum_{n<=c} Lambda(n) chi(n) n^{-1/2} [g(log n) + g(-log n)]
  g(x)   = int f(y) f(y-x) dy   (f zero-extended),  g_e = even part
  w(x)   = e^{-x/2} / sinh(x)
  kappa_a = log(q/pi) + int_0^{2a} (e^{-2x}/x - w(x)) dx + E1(4a)
Basis: orthonormal Legendre phi_k(y) = sqrt((2k+1)/(2a)) P_k(y/a), split by parity.
All arithmetic in arb (python-flint) at ctx.prec bits; eigen-decomposition in mpmath.
"""
import math
from flint import arb, arb_mat, ctx
import mpmath as mp


def chi4(n):
    if n % 2 == 0:
        return 0
    return 1 if n % 4 == 1 else -1


def prime_powers_upto(c):
    out = []  # (n, p)
    for p in range(3, int(c) + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            n = p
            while n <= c:
                out.append((n, p))
                n *= p
    return sorted(out)


_gl_cache = {}


def gl_nodes(n):
    if (n, ctx.prec) not in _gl_cache:
        xs, ws = [], []
        for k in range(n):
            x, w = arb.legendre_p_root(n, k, weight=True)
            xs.append(x)
            ws.append(w)
        _gl_cache[(n, ctx.prec)] = (xs, ws)
    return _gl_cache[(n, ctx.prec)]


def leg_rows(points, a, kmax):
    """rows[m][k] = phi_k(points[m]) for k=0..kmax (orthonormal on [-a,a])."""
    norms = [arb((2 * k + 1)).sqrt() / (2 * a).sqrt() for k in range(kmax + 1)]
    rows = []
    for y in points:
        u = y / a
        vals = [arb(1), u]
        p0, p1 = vals
        for k in range(1, kmax):
            p2 = ((2 * k + 1) * u * p1 - k * p0) / (k + 1)
            vals.append(p2)
            p0, p1 = p1, p2
        rows.append([vals[k] * norms[k] for k in range(kmax + 1)])
    return rows


def corr_blocks(x, a, N, L):
    """G(x)_{jk} = int phi_j(y) phi_k(y-x) dy for 0<=x<=2a, returned per parity."""
    xs, ws = gl_nodes(L)
    lo, hi = x - a, a
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    ys = [mid + half * t for t in xs]
    W = [half * w for w in ws]
    R1 = leg_rows(ys, a, N)
    R2 = leg_rows([y - x for y in ys], a, N)
    out = {}
    for par in (0, 1):
        D = list(range(par, N + 1, 2))
        A = arb_mat([[R1[m][k] * W[m] for k in D] for m in range(L)])
        B = arb_mat([[R2[m][k] for k in D] for m in range(L)])
        out[par] = A.transpose() * B
    return out


def build_Q(c, N, M=None, L=None, verbose=False, a=None):
    if a is None:
        a = arb(c).log() / 2
    else:
        a = arb(a)
        c = float((2 * a).exp().mid())
    if M is None:
        M = N + 80
    if L is None:
        L = N + 2
    xs, ws = gl_nodes(M)
    two_a = 2 * a
    # kappa_a
    s = arb(0)
    for t, wt in zip(xs, ws):
        x = a * (t + 1)
        s += a * wt * ((-2 * x).exp() / x - (-x / 2).exp() / x.sinh())
    mp.mp.prec = ctx.prec
    e1 = mp.e1(4 * a2m(a))
    m1, ex1 = mp.mpf(e1).man_exp
    kappa = arb(4 / arb.pi()).log() + s + arb(m1) * arb(2) ** ex1
    blocks = {}
    sizes = {}
    for par in (0, 1):
        n = len(range(par, N + 1, 2))
        sizes[par] = n
        blocks[par] = arb_mat(n, n)
    wsum = arb(0)
    for i, (t, wt) in enumerate(zip(xs, ws)):
        x = a * (t + 1)
        wx = a * wt * (-x / 2).exp() / x.sinh()
        wsum += wx
        G = corr_blocks(x, a, N, L)
        for par in (0, 1):
            blocks[par] -= (G[par] + G[par].transpose()) * (wx / 2)
        if verbose and i % 20 == 0:
            print('  x-node', i, '/', M, flush=True)
    for par in (0, 1):
        n = sizes[par]
        I = arb_mat([[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)])
        blocks[par] += I * (wsum + kappa)
    for (n, p) in prime_powers_upto(int(math.floor(c))):
        ch = chi4(n)
        coef = arb(p).log() * ch / arb(n).sqrt()
        G = corr_blocks(arb(n).log(), a, N, L)
        for par in (0, 1):
            blocks[par] -= (G[par] + G[par].transpose()) * coef
    return a, blocks


def a2m(x):
    m, e = x.mid().man_exp()
    return mp.mpf((int(m), int(e)))


def to_mp(Mat):
    n = Mat.nrows()
    return mp.matrix([[a2m(Mat[i, j]) for j in range(n)] for i in range(n)])


def eig_parity(Mat):
    A = to_mp(Mat)
    E, V = mp.eigsy(A)
    idx = sorted(range(len(E)), key=lambda i: E[i])
    E = [E[i] for i in idx]
    V = [[V[r, i] for r in range(V.rows)] for i in idx]
    # fix sign: positive mean component for even, positive leading-odd coefficient for odd
    for k in range(len(V)):
        if V[k][0] < 0:
            V[k] = [-x for x in V[k]]
    return E, V


def boundary_vals(V, a, par, N):
    """v(a) for coefficient vectors V in the parity basis."""
    D = list(range(par, N + 1, 2))
    aa = a2m(a)
    nr = [mp.sqrt(mp.mpf(2 * k + 1) / (2 * aa)) for k in D]
    return [mp.fsum(v[i] * nr[i] for i in range(len(D))) for v in V]
