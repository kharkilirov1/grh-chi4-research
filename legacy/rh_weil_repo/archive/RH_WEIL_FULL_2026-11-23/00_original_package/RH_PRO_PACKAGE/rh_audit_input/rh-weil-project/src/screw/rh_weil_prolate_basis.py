r"""
rh_weil_prolate_basis.py
========================
Independent-basis cross-check of the CCM localized Weil form, at high precision.

MOTIVATION
----------
arXiv:2605.20224 notes that a *prolate-basis* implementation of the
Connes-Consani-Moscovici Galerkin "would be a genuinely distinct path in the
literature ... but is not yet reported by any group."  The float64 engine
(rh_weil_prolate_full.py) had a DPSS path on an M=1400 grid, but a grid-DPSS
cannot be diagonalized at high precision (an M x M eigenproblem).

WHAT THIS DOES (high precision, no grid)
----------------------------------------
The prolate spheroidal functions are the eigenfunctions of the Slepian
concentration operator.  We solve that eigenproblem EXACTLY in the even-cosine
basis, then run the SAME Weil-form Galerkin in the prolate basis:

    Q_prolate(K) = A_K^T  Qev  A_K ,    A = eigenvectors of the concentration B,

where Qev is the exact (moment-assembled) cosine-basis Weil matrix
(see rh_weil_prolate_hp.py) and A_K are the K most-concentrated prolate vectors.
The spectrum is read from the same rational g(z); note the DPSS Fourier
extraction xih(z) = \int xi(x) cos(zx) dx equals  sin(zL/2) * g(z)  up to scale,
so its non-lattice zeros are exactly the zeros of g(z).

Two concentration operators are provided:
  * spectral z-band  (concentrate the function's Fourier content in |z| <= Z) --
    the principled choice for this problem; matches the band of Riemann zeros.
  * time interval    (concentrate on [-T/2, T/2]) -- provided for comparison.

FINDINGS (lam^2 = 13, 9 primes, dps ~ 24-28)
--------------------------------------------
  * FULL RANK: prolate == cosine == Riemann zeros to ~1e-22  =>  the zeros are
    basis-independent (NOT an artifact of the trig/cosine basis).  This is the
    cross-check that was missing from the literature.
  * TRUNCATION: the spectral-band prolate basis wins at small K (e.g. K=12 gives
    ~1e-6 vs the cosine ~1e-3), then plateaus near the band edge z=Z while the
    cosine basis races ahead in the middle; both meet at full rank.  Net: a valid
    independent path; efficiency is concentration-dependent, not a large win.
  * The time-interval concentration (T=L/2) is *worse* than cosines under
    truncation (the Weil ground state is not concentrated there).

Self-adjointness (CCM theory) keeps the constructed zeros on the line; whether
they converge to ALL the true zeros as lambda -> infinity remains OPEN.

Usage:
    python3 rh_weil_prolate_basis.py
"""
import math
import mpmath


def assemble_Qev(lam2, N, dps):
    """Exact even-cosine-basis Weil matrix (moment assembly); see rh_weil_prolate_hp.py."""
    mpmath.mp.dps = dps
    mpf = mpmath.mpf
    L = mpmath.log(lam2)
    BND = (mpmath.euler + mpmath.log(4 * mpmath.pi)
           - mpmath.log((mpmath.e**L + 1) / (mpmath.e**L - 1))) / 2
    Mx = int(math.floor(lam2 + 1e-9))
    sv = [True] * (Mx + 1); sv[0] = sv[1] = False
    for p in range(2, int(Mx**0.5) + 1):
        if sv[p]:
            for q in range(p * p, Mx + 1, p): sv[q] = False
    KP, W = [], []
    for p in range(2, Mx + 1):
        if sv[p]:
            lp = mpmath.log(p); pk = p
            while pk <= Mx: KP.append(pk); W.append(lp / mpmath.sqrt(mpf(pk))); pk *= p
    Tn = [mpmath.log(mpf(k)) for k in KP]; w = 2 * mpmath.pi / L
    GR = lambda y: mpmath.e**(y / 2) / (mpmath.e**y - mpmath.e**(-y))
    G0 = lambda y: mpmath.e**(y / 2) + mpmath.e**(-y / 2)
    Ps=[];Pc=[];Pcy=[];As=[];Ac=[];Acy=[];pS=[];pC=[];pY=[]
    for k in range(N + 1):
        a = w * k
        Ps.append(mpmath.quad(lambda y: mpmath.sin(a*y)*G0(y), [0, L]))
        Pc.append(mpmath.quad(lambda y: mpmath.cos(a*y)*G0(y), [0, L]))
        Pcy.append(mpmath.quad(lambda y: y*mpmath.cos(a*y)*G0(y), [0, L]))
        As.append(mpmath.quad(lambda y: mpmath.sin(a*y)*GR(y), [0, L]))
        Ac.append(mpmath.quad(lambda y: (mpmath.cos(a*y)-1)*GR(y), [0, L]))
        Acy.append(mpmath.quad(lambda y: y*mpmath.cos(a*y)*GR(y), [0, L]))
        pS.append(sum(W[j]*mpmath.sin(a*Tn[j]) for j in range(len(KP))))
        pC.append(sum(W[j]*mpmath.cos(a*Tn[j]) for j in range(len(KP))))
        pY.append(sum(W[j]*Tn[j]*mpmath.cos(a*Tn[j]) for j in range(len(KP))))
    sgn = lambda k: (k > 0) - (k < 0)
    def Qe(n, m):
        if n == m:
            an = abs(n)
            return (2*Pc[an]-(2/L)*Pcy[an])-(2*(Ac[an]+BND)-(2/L)*Acy[an])-(2*pC[an]-(2/L)*pY[an])
        d = mpmath.pi * (n - m)
        return ((sgn(m)*Ps[abs(m)]-sgn(n)*Ps[abs(n)])/d)-((sgn(m)*As[abs(m)]-sgn(n)*As[abs(n)])/d)-((sgn(m)*pS[abs(m)]-sgn(n)*pS[abs(n)])/d)
    NS = list(range(-N, N + 1)); K = len(NS); Qf = mpmath.matrix(K, K)
    for i in range(K):
        for j in range(i, K):
            v = Qe(NS[i], NS[j]); Qf[i, j] = v; Qf[j, i] = v
    P = mpmath.matrix(K, N + 1); i0 = NS.index(0); P[i0, 0] = mpf(1)
    for q in range(1, N + 1):
        P[NS.index(q), q] = 1/mpmath.sqrt(2); P[NS.index(-q), q] = 1/mpmath.sqrt(2)
    return P.T * Qf * P, N, w, float(L)


def concentration_spectral(N, L, Z):
    """Slepian concentration: maximize Fourier content in |z| <= Z (z-band)."""
    L = mpmath.mpf(L); sq2L = mpmath.sqrt(2 / L)
    def uhat(a):
        if a == 0:
            return lambda z: (2/mpmath.sqrt(L))*mpmath.sin(z*L/2)/z
        pa = 2*mpmath.pi*a/L; s = (-1)**a
        return lambda z: s*sq2L*2*z*mpmath.sin(z*L/2)/(z*z-pa*pa)
    U = [uhat(a) for a in range(N + 1)]
    B = mpmath.matrix(N + 1, N + 1)
    for a in range(N + 1):
        for b in range(a, N + 1):
            bks = sorted({x for x in (2*mpmath.pi*a/L, 2*mpmath.pi*b/L) if 0 < x < Z})
            pts = [mpmath.mpf(0)] + bks + [mpmath.mpf(Z)]
            ua, ub = U[a], U[b]
            v = 2 * mpmath.quad(lambda z: ua(z)*ub(z), pts)
            B[a, b] = v; B[b, a] = v
    return B


def concentration_time(N, L, T):
    """Slepian concentration on the time interval [-T/2, T/2]."""
    L = mpmath.mpf(L); J = lambda m: T if m == 0 else (L/(mpmath.pi*m))*mpmath.sin(mpmath.pi*m*T/L)
    C = mpmath.matrix(N + 1, N + 1); C[0, 0] = T / L
    for q in range(1, N + 1):
        C[0, q] = C[q, 0] = mpmath.sqrt(2)*mpmath.sin(mpmath.pi*q*T/L)/(mpmath.pi*q)
    for a in range(1, N + 1):
        for b in range(a, N + 1):
            v = (J(a-b)+J(a+b))/L; C[a, b] = v; C[b, a] = v
    return C


def _ground(Q):
    E, V = mpmath.eigsy(Q); idx = min(range(Q.rows), key=lambda t: E[t]); return V[:, idx]


def _zeros_from_u(xiu, N, w, scan_z):
    NS = list(range(-N, N + 1)); poles = [w*n for n in NS]
    xi = [xiu[0] if n == 0 else xiu[abs(n)]/mpmath.sqrt(2) for n in NS]
    g = lambda z: sum(xi[t]/(z-poles[t]) for t in range(len(xi)))
    Pp = sorted(poles); st = mpmath.mpf('0.04'); nn = int((scan_z-0.5)/0.04)
    zs = [mpmath.mpf('0.5')+i*st for i in range(nn)]; gv = [g(z) for z in zs]; out = []
    for i in range(len(zs)-1):
        if gv[i]*gv[i+1] < 0 and not any(zs[i] < p < zs[i+1] for p in Pp):
            a, b = zs[i], zs[i+1]
            for _ in range(110):
                mm = (a+b)/2; fm = g(mm)
                if gv[i]*fm <= 0: b = mm
                else: a = mm
            out.append((a+b)/2)
    return sorted(out)


def median_error(xiu_full, N, w, gam, scan_z):
    zer = _zeros_from_u(xiu_full, N, w, scan_z)
    es = sorted(abs(min(zer, key=lambda z: abs(z-gk)) - gk) for gk in gam)
    return es[len(es)//2]


if __name__ == "__main__":
    LAM2, Nb, DPS, Z = 13, 30, 24, 48
    Qev, N, w, L = assemble_Qev(LAM2, Nb, DPS)
    B = concentration_spectral(N, L, Z)
    Ec, Vc = mpmath.eigsy(B)
    order = sorted(range(N + 1), key=lambda t: -Ec[t])
    gam = [mpmath.zetazero(k).imag for k in range(1, 10)]
    print(f"CCM Weil form | lam^2={LAM2}, cosine band Nb={Nb}, prolate z-band Z={Z}, dps={DPS}")
    print(f"{'K':>4} {'cosine basis':>16} {'prolate(z-band)':>18}   median |error|, gamma_1..9")
    for Kf in [8, 12, 16, 20, 24, 31]:
        cc = _ground(Qev[:Kf, :Kf])
        xc = [cc[t] for t in range(Kf)] + [mpmath.mpf(0)] * (N + 1 - Kf)
        AK = mpmath.matrix(N + 1, Kf)
        for col, j in enumerate(order[:Kf]):
            for r in range(N + 1):
                AK[r, col] = Vc[r, j]
        cp = _ground(AK.T * Qev * AK); xpv = AK * cp; xp = [xpv[t] for t in range(N + 1)]
        print(f"{Kf:>4} {mpmath.nstr(median_error(xc,N,w,gam,45),4):>16} "
              f"{mpmath.nstr(median_error(xp,N,w,gam,45),4):>18}")
    print("full rank => identical zeros (basis independence); see CCM_weil_finding.md")
