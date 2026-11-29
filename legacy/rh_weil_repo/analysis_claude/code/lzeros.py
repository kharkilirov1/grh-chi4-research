"""Zeros 1/2 + i*gamma of L(s, chi_4), 0 < gamma < Tmax, via sign changes of the real function
Z(t) = Lambda(1/2+it) * exp(pi t/4),  Lambda(s) = (4/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi_4)."""
import sys, json
import mpmath as mp

mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 30
Tmax = float(sys.argv[1]) if len(sys.argv) > 1 else 160
chi = [0, 1, 0, -1]


def Z(t):
    s = mp.mpf(0.5) + 1j * mp.mpf(t)
    v = (mp.mpf(4) / mp.pi) ** ((s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, chi) * mp.exp(mp.pi * t / 4)
    return v.real


zeros = []
step = 0.04
t = mp.mpf(0.5)
zp = Z(t)
while t < Tmax:
    t2 = t + step
    z2 = Z(t2)
    if zp * z2 < 0:
        r = mp.findroot(Z, (t, t2), solver='anderson')
        zeros.append(r)
    t, zp = t2, z2
print(len(zeros), 'zeros up to', Tmax, ' first:', [mp.nstr(z, 15) for z in zeros[:3]])
json.dump([mp.nstr(z, mp.mp.dps - 2) for z in zeros], open(f'zeros_chi4_{int(Tmax)}.json', 'w'))
# sanity: Riemann-von Mangoldt count  N(T) ~ (T/2pi) log(4T/(2 pi e)) + 1/8 (approx)
T = mp.mpf(Tmax)
print('RvM estimate', mp.nstr(T / (2 * mp.pi) * mp.log(4 * T / (2 * mp.pi * mp.e)), 6))
