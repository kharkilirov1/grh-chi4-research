"""Euler-tail Krein filling for Q_c^(sigma): symbol S_sigma(x) = arch + 2 Re F'/F(sigma+ix).
Identity (sigma > sigma_abs): Q_c^(sigma) = Toeplitz_a(S_sigma) for EVERY c  =>  lambda0 >= inf_x S_sigma.
chi4 : F = L(s,chi4), arch = log(4/pi) + Re digamma((sigma+1)/2 + ix/2)
DH   : F = f_DH,      arch = log(5/pi) + Re digamma((sigma+1)/2 + ix/2)
Certified min for chi4 on [0,X(sigma)]: grid min - Lip*h/2, Lip = psi'((sigma+1)/2)/2 + 2*sum Lambda(n) log n n^-sigma.
usage: python3 geomS2.py chi4|DH sigma [xmax] [npts]
"""
import sys, mpmath as mp
mp.mp.dps = 20
kind = sys.argv[1]; sig = mp.mpf(sys.argv[2])
CH = [0, 1, 0, -1]
kap = (mp.sqrt(10 - 2*mp.sqrt(5)) - 2)/(mp.sqrt(5) - 1)
A5 = [0, 1, kap, -kap, -1]
q = 4 if kind == 'chi4' else 5

def arch(s, x): return mp.log(q/mp.pi) + mp.re(mp.digamma((s + 1)/2 + 0.5j*x))

def logder(s):  # F'/F at complex s
    if kind == 'chi4':
        return mp.dirichlet(s, CH, 1)/mp.dirichlet(s, CH)
    F = sum(A5[j]*mp.zeta(s, mp.mpf(j)/5) for j in range(1, 5))
    dF = sum(A5[j]*mp.zeta(s, mp.mpf(j)/5, 1) for j in range(1, 5))
    return dF/F - mp.log(5)          # f = 5^-s * sum a_j zeta(s,j/5)

def S(s, x):
    if kind == "DH" and s == 1 and abs(x) < mp.mpf("1e-2"):
        # removable singularity: zeta(s,a) poles cancel (sum a_j = 0); evaluate at higher precision
        with mp.workdps(80):
            v = arch(s, x) + 2*mp.re(logder(s + 1j*max(abs(x), mp.mpf("1e-30"))))
        return +v
    return arch(s, x) + 2*mp.re(logder(s + 1j*x))

def B(s):     # trivial Euler-product bound |2 Re L'/L| <= 2 sum_{n odd} Lambda(n) n^-s  (chi4 only)
    z = mp.zeta(s); dz = mp.zeta(s, 1, 1)
    return 2*(-dz/z - mp.log(2)/(mp.power(2, s) - 1))

def B2(s):    # 2 sum_{n odd} Lambda(n) log n n^-s  = 2 d/ds [ zeta'/zeta + log2/(2^s-1) ]
    return 2*mp.diff(lambda t: mp.zeta(t, 1, 1)/mp.zeta(t) + mp.log(2)/(mp.power(2, t) - 1), s)

xmax = mp.mpf(sys.argv[3]) if len(sys.argv) > 3 else None
npts = int(sys.argv[4]) if len(sys.argv) > 4 else 4001
if kind == 'chi4' and sig > 1:
    b = B(sig)
    X = mp.mpf(0) if arch(sig, 0) >= b else mp.findroot(lambda x: arch(sig, x) - b, mp.mpf(5)*mp.e**b)
    if xmax is None: xmax = X
    lip = mp.psi(1, (sig + 1)/2)/2 + B2(sig)
    print(f'chi4 sigma={sig}: B={mp.nstr(b,6)} X(sigma)={mp.nstr(X,6)} Lip={mp.nstr(lip,5)}', flush=True)
else:
    X = None; lip = None
    if xmax is None: xmax = mp.mpf(400)
xs = [xmax*k/(npts - 1) for k in range(npts)]
vals = [S(sig, x) for x in xs]
i = min(range(npts), key=lambda k: vals[k])
h = xmax/(npts - 1)
out = f'{kind} sigma={mp.nstr(sig,4)}: min S on [0,{mp.nstr(xmax,6)}] = {mp.nstr(vals[i],8)} at x={mp.nstr(xs[i],6)}; S(0)={mp.nstr(vals[0],8)}'
if lip is not None:
    out += f'; certified lower bound = {mp.nstr(vals[i]-lip*h/2,6)} (h={mp.nstr(h,3)})'
    if X is not None and xmax >= X: out += '  [covers |x|>=X by trivial bound]'
print(out, flush=True)
