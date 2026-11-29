"""Dual-route check of the symbol S_sigma(x) for L(s, chi_4).

Route 1 (no zeros): S_sigma(x) = log(4/pi) + Re psi((sigma+1)/2 + i x/2) - 2 Re(-L'/L(sigma + i x)),
                     L via Hurwitz zeta.
Route 2 (zeros):     S_sigma(x) = 2 * sum_rho (sigma - beta) / ((sigma - beta)^2 + (x - gamma)^2),
                     zeros on the line (beta = 1/2) up to T = 400 from the project file, tail by density.
Claim under test: Route1 == Route2 (Hadamard product identity), hence S_1 > 0 whenever all beta < 1.
"""
import json
import sys
import mpmath as mp

mp.mp.dps = 30
zeros_path = sys.argv[1]
gam = [mp.mpf(g) for g in json.load(open(zeros_path))]
T0 = gam[-1]


def L_and_dL(s):
    a1 = mp.zeta(s, mp.mpf(1) / 4)
    a2 = mp.zeta(s, mp.mpf(3) / 4)
    d1 = mp.zeta(s, mp.mpf(1) / 4, 1)
    d2 = mp.zeta(s, mp.mpf(3) / 4, 1)
    f = mp.power(4, -s)
    L = f * (a1 - a2)
    dL = -mp.log(4) * L + f * (d1 - d2)
    return L, dL


def S_route1(sigma, x):
    s = mp.mpc(sigma, x)
    L, dL = L_and_dL(s)
    arch = mp.log(4 / mp.pi) + mp.re(mp.digamma(mp.mpc((sigma + 1) / 2, x / 2)))
    return arch - 2 * mp.re(-dL / L)


def S_route2(sigma, x):
    w = mp.mpf(sigma) - mp.mpf(1) / 2
    tot = mp.mpf(0)
    for g in gam:
        tot += w / (w * w + (x - g) ** 2) + w / (w * w + (x + g) ** 2)
    dens = lambda t: mp.log(4 * t / (2 * mp.pi)) / (2 * mp.pi)
    tail = mp.quad(lambda t: dens(t) * (w / (w * w + (x - t) ** 2) + w / (w * w + (x + t) ** 2)), [T0, 2 * T0, 10 * T0, mp.inf])
    return 2 * (tot + tail)


print('L(1,chi4) =', mp.nstr(L_and_dL(mp.mpf(1) + mp.mpf('1e-25'))[0], 12), ' pi/4 =', mp.nstr(mp.pi / 4, 12))
for sigma in (1, 1.5):
    for x in (0, 10, 50, 150):
        r1 = S_route1(sigma, x)
        r2 = S_route2(sigma, x)
        print(f'sigma={sigma} x={x}: route1={mp.nstr(r1, 8)}  route2(zeros)={mp.nstr(r2, 8)}  diff={mp.nstr(r1 - r2, 3)}')

import os
if os.environ.get('NOGRID'): sys.exit(0)
# Grid scan of route 1 at sigma = 1
mp.mp.dps = 20
best = (None, mp.inf)
x = mp.mpf(0)
XMAX=mp.mpf(os.environ.get('XMAX','1000'))
while x <= XMAX:
    v = S_route1(1, x)
    if v < best[1]:
        best = (x, v)
    x += mp.mpf(os.environ.get('STEP','0.5'))
print('min S_1 on [0,XMAX]:', mp.nstr(best[1], 8), 'at x =', best[0])
