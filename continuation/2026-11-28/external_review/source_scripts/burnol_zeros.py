import mpmath as mp

mp.mp.dps = 30

# Compute zeros of L(s, chi_4) = 4^(-s) * (zeta(s, 1/4) - zeta(s, 3/4)) on Re(s) = 1/2!
def L_chi4(s):
    return mp.power(4, -s) * (mp.hurwitz(s, mp.mpf('0.25')) - mp.hurwitz(s, mp.mpf('0.75')))

def L_chi12(s):
    # chi_12: +1 at 1, 11; -1 at 5, 7 mod 12
    return mp.power(12, -s) * (
        mp.hurwitz(s, mp.mpf(1)/12)
        - mp.hurwitz(s, mp.mpf(5)/12)
        - mp.hurwitz(s, mp.mpf(7)/12)
        + mp.hurwitz(s, mp.mpf(11)/12)
    )

# Find all zeros of L_chi4(1/2 + i*t) for 0 < t < 80
# Use hardy Z-like real function on critical line or findroot on grid
zeros_t = []
ts = [mp.mpf(k) * mp.mpf('0.25') for k in range(1, 320)]
vals = [L_chi4(mp.mpf('0.5') + 1j * t) for t in ts]
# Functional equation phase for chi_4 (odd primitive mod 4):
# Lambda(s) = (4/pi)^((s+1)/2) Gamma((s+1)/2) L(s, chi_4), real on Re(s)=1/2?
# Wait: root number of chi_4: tau(chi_4) = 2i, i^(-1) * 2i / 2 = 1! Yes, Lambda(1/2+it) is REAL!
def Z_chi4(t):
    s = mp.mpf('0.5') + 1j * t
    return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * L_chi4(s))

zvals = [Z_chi4(t) for t in ts]
for i in range(len(ts) - 1):
    if zvals[i] * zvals[i+1] < 0:
        r = mp.findroot(Z_chi4, (ts[i], ts[i+1]), solver='anderson')
        zeros_t.append(r)

print(f"Found {len(zeros_t)} positive zeros up to t=80. First 5:", [float(z) for z in zeros_t[:5]])

# Sum over +/- zeros (factor of 2 for Re):
S_11 = mp.mpf(0)
S_HH = mp.mpf(0)
S_1H = mp.mpf(0)

for t in zeros_t:
    rho = mp.mpf('0.5') + 1j * t
    Lp = mp.diff(L_chi4, rho)
    L12 = L_chi12(rho)
    w = 2 / (abs(rho * Lp) ** 2)  # factor 2 for rho and conj(rho)
    S_11 += w
    S_HH += w * (abs(L12) ** 2)
    S_1H += w * mp.re(L12)
    if len(zeros_t) <= 5 or t == zeros_t[0]:
        print(f"t1={float(t):.6f}: |rho*L'(rho)|^2={float(abs(rho*Lp)**2):.6f}, L(rho,chi12)={mp.nstr(L12, 8)}")

cos2_pred = (S_1H ** 2) / (S_11 * S_HH)
print(f"\nBurnol constants (from {len(zeros_t)} pairs of zeros):")
print(f"C_11  = {float(S_11):.8f}")
print(f"C_HH  = {float(S_HH):.8f}")
print(f"C_1H  = {float(S_1H):.8f}")
print(f"Predicted asymptotic cos^2(q_k, r_k) = C_1H^2 / (C_11 * C_HH) = {float(cos2_pred):.8f}")

