"""qcf_sin.py — closed-form Weil matrices in the sine (Dirichlet) basis.

Basis: s_j(t) = sqrt(2/L) sin(pi j t / L), j = 1..K, on [0, Lambda]; all windows
W_A = sum A_ij s_i * ~s_j vanish at the support endpoints: the classical Weil cone.

Closed forms (tau-derivation in PROOF7):
  C^D_ij(t) = (N^2/2)[ ((-1)^{i+j} s_j - s_i)/(w_i - w_j) + ((-1)^{i+j} s_j + s_i)/(w_i + w_j) ]
  C^D_jj(t) = (N^2/2)[ (L-t) cos(w_j t) + s_j / w_j ]
  parity: Cs^D = (C+C^T)/2 = 0 for odd i+j; = C for even i+j.
Arch via the same Gauss series; pole via sine-exp integrals; Watson orders:
  Cs'(0) = 0 (boundary seam gone),  Cs^{(2r)}(0) = (-1)^r w_j^{2r} delta_ij,
  Cs^{(2r+1)}(0) = -N^2 (-1)^r w_i w_j h_{r-1},  h_s = sum_{a+b=s} w_i^{2a} w_j^{2b}.
"""
import numpy as np
from scipy.special import digamma, polygamma

def CD_matrix_at(t, K, L):
    j = np.arange(1, K + 1)
    w = np.pi * j / L
    N2 = 2.0 / L
    s = np.sin(w * t); c = np.cos(w * t)
    sg = (-1.0) ** (j[:, None] + j[None, :])
    si = s[:, None]; sj = s[None, :]
    wi = w[:, None]; wj = w[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        T1 = (sg * sj - si) / (wi - wj)
        T2 = (sg * sj + si) / (wi + wj)
    M = 0.5 * (T1 + T2)
    d = np.arange(K)
    M[d, d] = 0.5 * ((L - t) * c + s / w)
    return N2 * M

def sieve_prime_powers(P):
    sv = np.ones(P + 1, bool); sv[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if sv[i]: sv[i * i::i] = False
    primes = np.nonzero(sv)[0]
    ns, lgs = [], []
    for p in primes:
        lp = np.log(p); n = p
        while n <= P:
            ns.append(n); lgs.append(lp); n *= p
    return np.array(ns, np.int64), np.array(lgs)

def QD_prime(P, K, L):
    """vector-sum assembly: S_j, U_j, T_j over prime powers."""
    ns, lgs = sieve_prime_powers(P)
    j = np.arange(1, K + 1); w = np.pi * j / L
    S = np.zeros(K); U = np.zeros(K); T = np.zeros(K)
    for n, lp in zip(ns, lgs):
        t = np.log(float(n))
        if t >= L: continue
        coef = 2.0 * lp / np.sqrt(float(n))
        a = w * t
        S += coef * np.sin(a); cc = np.cos(a)
        U += coef * cc; T += coef * (t * cc)
    N2 = 2.0 / L
    sg = (-1.0) ** (j[:, None] + j[None, :])
    Si = S[:, None]; Sj = S[None, :]
    wi = w[:, None]; wj = w[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        M = 0.5 * ((sg * Sj - Si) / (wi - wj) + (sg * Sj + Si) / (wi + wj))
    d = np.arange(K)
    M[d, d] = 0.5 * (L * U - T + S / w)
    Q = N2 * M
    return np.where((j[:, None] + j[None, :]) % 2 == 0, Q, 0.0)

def QD_pole(K, L):
    j = np.arange(1, K + 1); w = np.pi * j / L
    N = np.sqrt(2.0 / L)
    # int_0^L sin(wt) e^{ct} dt = (w - e^{cL}(w cos wL - c sin wL))/(c^2+w^2); sin(wL)=0, cos=(-1)^j
    def I(c): return N * w * (1.0 - ((-1.0) ** j) * np.exp(c * L)) / (c * c + w * w)
    u = I(-0.5); v = I(0.5)
    return np.outer(u, v) + np.outer(v, u)

def QD_arch(K, L, s0=0.25, logq_over_pi=None, M=1500):
    if logq_over_pi is None: logq_over_pi = -np.log(np.pi)
    j = np.arange(1, K + 1); w = np.pi * j / L
    N2 = 2.0 / L
    sgj = (-1.0) ** j
    SA = np.zeros(K); SB = np.zeros(K); SC = np.zeros(K); Sinv = 0.0
    for m in range(M + 1):
        c = 2.0 * (m + s0); e = np.exp(-c * L); D = c * c + w * w
        SA += w * (1 - sgj * e) / D                    # Isn
        SB += c * (1 - sgj * e) / D                    # Ic
        SC += -(1 - sgj * e) / D - c * L * sgj * e / D + 2.0 * c * c * (1 - sgj * e) / (D * D)  # Itcos = -d/dc[Ic]; FIXED (orig had c<->w swap + dropped -(1-sg e)/D term -> low-freq diagonal arch error)
        Sinv += 1.0 / c
    sg = (-1.0) ** (j[:, None] + j[None, :])
    Ai = SA[:, None]; Aj = SA[None, :]
    wi = w[:, None]; wj = w[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        M2 = 0.5 * ((sg * Aj - Ai) / (wi - wj) + (sg * Aj + Ai) / (wi + wj))
    d = np.arange(K)
    M2[d, d] = 0.5 * (L * SB - SC + SA / w)
    Is_sum = N2 * np.where((j[:, None] + j[None, :]) % 2 == 0, M2, 0.0)
    Q = (digamma(s0) + logq_over_pi) * np.eye(K) + 2.0 * (Sinv * np.eye(K) - Is_sum)
    # Watson tail: Cs'(0)=0 ; even orders diag ; odd 2r+1 (r>=1): -N^2(-1)^r wi wj h_{r-1}
    x = M + 1 + s0
    z3 = -polygamma(2, x) / 2.0      # S3 = sum_{m>M} (m+s0)^-3
    z4 = polygamma(3, x) / 6.0       # S4
    z5 = -polygamma(4, x) / 24.0     # S5
    z6 = polygamma(5, x) / 120.0     # S6
    par = (j[:, None] + j[None, :]) % 2 == 0
    # tail term of order k: -2*Cs^{(k)}(0)*S_{k+1}/2^{k+1}
    Q += np.diag(w * w) * (z3 / 4.0)                       # k=2: Cs''(0) = -w^2 d_ij
    Q -= (N2 * wi * wj * par) * (z4 / 8.0)                 # k=3: Cs'''(0) = +N^2 wi wj
    Q -= np.diag(w ** 4) * (z5 / 16.0)                     # k=4: Cs''''(0) = +w^4 d_ij
    Q += (N2 * wi * wj * (wi * wi + wj * wj) * par) * (z6 / 32.0)  # k=5: Cs5(0) = -N^2 wi wj h1
    return Q

def build_QD(P, K, M=1500):
    L = np.log(float(P))
    return QD_arch(K, L, M=M) + QD_pole(K, L) - QD_prime(P, K, L)
