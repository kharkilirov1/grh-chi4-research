"""
rh_weil_prolate_full.py  (recreated from user paste)
"""
import math
import numpy as np
import mpmath
from scipy.signal import correlate
from scipy.signal.windows import dpss

LAMBDA = math.sqrt(13.0)
L      = 2.0 * math.log(LAMBDA)                 # = log 13
EULER  = 0.5772156649015329
M      = 1400
X      = np.linspace(-L / 2, L / 2, M); DX = X[1] - X[0]
YG     = np.arange(M) * DX

def von_mangoldt(Mx):
    s = np.ones(Mx + 1, bool); s[:2] = False
    for p in range(2, int(Mx**0.5) + 1):
        if s[p]: s[p*p::p] = False
    ks, lam = [], []
    for p in np.nonzero(s)[0].tolist():
        lp = math.log(p); pk = p
        while pk <= Mx: ks.append(pk); lam.append(lp); pk *= p
    return np.array(ks, float), np.array(lam, float)
KP, LAM = von_mangoldt(int(math.floor(math.exp(L) + 1e-9)))
WK, LOGK = LAM * KP**-0.5, np.log(KP)
print(f"lambda^2 = {LAMBDA**2:.4f}   prime powers: {KP.astype(int).tolist()}")

BND = 0.5 * (EULER + math.log(4*math.pi) - math.log((math.exp(L)+1)/(math.exp(L)-1)))

G02 = np.exp(YG/2) + np.exp(-YG/2)
with np.errstate(divide='ignore', invalid='ignore'):
    GR = np.exp(YG/2) / (np.exp(YG) - np.exp(-YG))
GR[0] = 0.0

def qw_from_omega(omega):
    pole   = np.trapezoid(omega * G02, YG)
    integ  = (omega - omega[0]) * GR; integ[0] = 0.0
    arch   = np.trapezoid(integ, YG) + omega[0] * BND
    primes = float(np.sum(WK * np.interp(LOGK, YG, omega)))
    return pole - arch - primes

def zeta_gammas(m):
    return np.array([float(mpmath.zetazero(k).imag) for k in range(1, m + 1)])

def weil_trig(N):
    NS = np.arange(-N, N + 1); K = len(NS)
    def q_grid(n, m):
        if n == m:
            return 2.0 * (1 - YG/L) * np.cos(2*math.pi*n*YG/L)
        return (np.sin(2*math.pi*m*YG/L) - np.sin(2*math.pi*n*YG/L)) / (math.pi*(n-m))
    Q = np.zeros((K, K))
    for i, n in enumerate(NS):
        for j, m in enumerate(NS):
            if j < i: continue
            Q[i, j] = Q[j, i] = qw_from_omega(q_grid(n, m))
    return NS, 0.5 * (Q + Q.T)

def even_ground_trig(NS, Q):
    N = NS.max(); P = np.zeros((len(NS), N + 1)); i0 = np.where(NS == 0)[0][0]
    P[i0, 0] = 1.0
    for q in range(1, N + 1):
        P[np.where(NS == q)[0][0], q] = P[np.where(NS == -q)[0][0], q] = 1/math.sqrt(2)
    ev, vc = np.linalg.eigh(P.T @ Q @ P)
    return ev[0], ev[1]-ev[0], P @ vc[:, 0]

def spectrum_trig_rational(NS, xi, z_hi):
    poles = np.sort(2*math.pi*NS/L)
    g = lambda z: float(np.sum(xi / (z - 2*math.pi*NS/L)))
    zs = np.linspace(1e-4, z_hi, 200000); gv = np.array([g(z) for z in zs]); out = []
    for i in range(len(zs)-1):
        if gv[i]*gv[i+1] < 0 and not np.any((poles > zs[i]) & (poles < zs[i+1])):
            a, b, fa = zs[i], zs[i+1], gv[i]
            for _ in range(80):
                mm = .5*(a+b); fm = g(mm)
                if fa*fm <= 0: b = mm
                else: a, fa = mm, fm
            out.append(.5*(a+b))
    return np.sort(np.array(out))

def dpss_even_basis(NW, Kmax):
    seqs = dpss(M, NW, Kmax) / math.sqrt(DX)
    ev = [d for d in seqs if np.linalg.norm(d - d[::-1]) < 1e-6 * np.linalg.norm(d)]
    return np.array(ev)

def weil_dpss(PHI):
    K = len(PHI); Q = np.zeros((K, K)); c0 = M - 1
    for i in range(K):
        for j in range(i, K):
            corr = correlate(PHI[i], PHI[j], mode='full', method='fft') * DX
            omega = corr[c0:c0+M] + corr[c0::-1][:M]
            Q[i, j] = Q[j, i] = qw_from_omega(omega)
    return 0.5 * (Q + Q.T)

def spectrum_dpss_ft(PHI, c, z_hi, n_z=20000):
    xi = c @ PHI
    zs = np.linspace(1e-3, z_hi, n_z)
    xih = (np.cos(np.outer(zs, X)) @ xi) * DX
    out = []
    for i in range(len(zs)-1):
        if xih[i]*xih[i+1] < 0:
            z0, z1, v0, v1 = zs[i], zs[i+1], xih[i], xih[i+1]
            out.append(z0 - v0*(z1-z0)/(v1-v0))
    return np.sort(np.array(out))

def match(spec, gam):
    return np.array([abs(spec[np.argmin(np.abs(spec-g))] - g) for g in gam])

def run():
    gam = zeta_gammas(15); z_hi = gam[-1] + 5.0
    NS, Qt = weil_trig(N=40)
    e0t, gapt, xit = even_ground_trig(NS, Qt)
    st = spectrum_trig_rational(NS, xit, z_hi); et = match(st, gam)
    NW = 30.0; PHI = dpss_even_basis(NW, Kmax=64)
    Qd = weil_dpss(PHI); evd, vcd = np.linalg.eigh(Qd)
    e0d, gapd, c = evd[0], evd[1]-evd[0], vcd[:, 0]
    sd = spectrum_dpss_ft(PHI, c, z_hi); ed = match(sd, gam)
    print(f"\nTRIG : {len(NS)} funcs ({(len(NS)+1)//2} even)  eps0={e0t:.4e}  gap={gapt:.2e}")
    print(f"DPSS : {len(PHI)} even Slepian funcs (NW={NW}, band z<= {2*math.pi*NW/L:.1f})"
          f"  eps0={e0d:.4e}  gap={gapd:.2e}")
    print(f"\n   k |   gamma_k   |  TRIG match |  DPSS match")
    for k in range(15):
        print(f"  {k+1:3d} | {gam[k]:11.6f} | {et[k]:10.2e}  | {ed[k]:10.2e}")
    print(f"\n  median match  TRIG = {np.median(et):.2e}    DPSS = {np.median(ed):.2e}")
    print(f"  spurious zeros below {z_hi:.0f}   TRIG = {len(st)-15}   DPSS = {len(sd)-15}")
    print(f"  (lattice spacing 2pi/L = {2*math.pi/L:.3f}; both must beat it by orders)")

if __name__ == "__main__":
    run()
