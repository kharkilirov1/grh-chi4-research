import mpmath as mp
import math

mp.mp.dps = 35

# 1. Exact closed-form evaluation of B_11 = sum_{beta(rho)=0} 1/|rho|^2!
# Recall xi(s) = (4/pi)^((s+1)/2) * Gamma((s+1)/2) * L(s, chi_4).
# Since xi(s) = xi(1 - s) and xi(s) = xi(0) * prod_rho (1 - s/rho) (in symmetric pairs rho, 1-rho):
# xi'(s)/xi(s) = sum_rho 1/(s - rho).
# At s = 1: sum_rho 1/(1 - rho) = xi'(1)/xi(1)!
# Under GRH (or pairing rho with 1 - conj(rho)): if Re(rho) = 1/2, 1 - rho = conj(rho),
# and for pair {rho, conj(rho)}: 1/conj(rho) + 1/rho = 2*Re(rho)/|rho|^2 = 1/|rho|^2!
# Wait: SO sum_{all rho} 1/(1 - rho) = (1/2) * sum_{all rho} (1/(1-rho) + 1/rho) = (1/2) * sum_{all rho} 1/(rho*(1-rho))?
# CHECK! 1/(1 - rho) + 1/rho = (rho + 1 - rho) / (rho*(1 - rho)) = 1 / |rho|^2!!
# Wait: if we sum 1/(1 - rho) over ALL zeros rho (both Im > 0 and Im < 0):
# For a pair {rho, 1 - rho} = {1/2 + it, 1/2 - it}:
# 1/(1 - (1/2 + it)) + 1/(1 - (1/2 - it)) = 1/(1/2 - it) + 1/(1/2 + it) = 1 / (1/4 + t^2) = 1/|rho|^2!
# Wait: in B_11 from burnol_exact.py, we summed `2 / |rho|^2` over `t > 0` (because there are TWO zeros, +t and -t, EACH contributing 1/|rho|^2)!
# So sum_{all rho} 1/|rho|^2 = 2 * sum_{t > 0} 1/|rho|^2 = 2 * (xi'(1) / xi(1))!
# Let's compute L(1, chi_4) and L'(1, chi_4) analytically without 0/0!
# L(s, chi_4) = 4^(-s) * (zeta(s, 1/4) - zeta(s, 3/4)).
# Near s = 1, zeta(s, a) = 1/(s - 1) - digamma(a) + gamma_1(a)*(s - 1) + ...
# The 1/(s-1) poles CANCEL, so:
# L(1, chi_4) = (1/4) * (digamma(3/4) - digamma(1/4)) = pi / 4!
# Better: evaluate xi'(1)/xi(1) directly at s = 1 using L_reg(s) around s = 1 (away from 1 by derivative or series)!

def L_chi4_safe(s):
    if abs(s - 1) < 1e-10:
        # Use Euler-Maclaurin / Hurwitz series around s=1 or shift:
        # zeta(s, a) = a^(-s) + zeta(s, a + 1), still has pole; use mp.dirichlet!
        return mp.dirichlet(s, [0, 1, 0, -1])
    return mp.dirichlet(s, [0, 1, 0, -1])

def xi_chi4_safe(s):
    return mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * L_chi4_safe(s)

B11_exact = 2 * mp.diff(xi_chi4_safe, mp.mpf(1)) / xi_chi4_safe(mp.mpf(1))
# Also check explicit formula:
# xi'(1)/xi(1) = (1/2)*log(4/pi) + (1/2)*digamma(1) + L'(1, chi_4)/L(1, chi_4)
# = log(2) - (1/2)*log(pi) - gamma/2 + L'(1, chi_4)/(pi/4)!
Lp1 = mp.diff(L_chi4_safe, mp.mpf(1))
B11_formula = 2 * (mp.log(2) - mp.log(mp.pi)/2 - mp.euler/2 + Lp1 / (mp.pi / 4))
print("Exact B_11 = sum_{rho} 1/|rho|^2 =", mp.nstr(B11_exact, 25))
print("Formula check B_11               =", mp.nstr(B11_formula, 25))

# 2. Compute B_HH and B_1H accurately using zeros up to t = 500 + asymptotic tail estimate!
def L_chi12(s):
    return mp.dirichlet(s, [0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1])

def Z_chi4(t):
    s = mp.mpf('0.5') + 1j * t
    return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, [0, 1, 0, -1]))

# Finer grid up to t = 400 (note spacing around t=400 is 2*pi / log(4*400/(2*pi)) ~ 2*pi / 5.54 ~ 1.13; use step 0.12)
T_max = 300
step = mp.mpf('0.125')
n_steps = int(T_max / step)
ts = [mp.mpf(k) * step for k in range(1, n_steps + 1)]
mp.mp.dps = 20
zvals = [Z_chi4(t) for t in ts]

# Check exact zero count N(T, chi_4) by argument principle to verify ZERO missed zeros!
# Arg principle: N_+(T) = (1/pi) * Im(log xi(1/2 + i*T))? Wait: xi is real on critical line,
# N_+(T) = (1/pi) * [ (T/2)*log(2*T/(pi*e)) + Im(log Gamma(3/4 + i*T/2)) + (1/2)*log(4/pi)*... ]
# Exact Riemann-von Mangoldt for odd primitive char mod q=4:
# theta(T) = Im(log Gamma(3/4 + i*T/2)) + (T/2)*log(4/pi)
# N_+(T) = theta(T)/pi + (1/pi)*Arg L(1/2 + i*T, chi_4)
zeros_t = []
for i in range(len(ts) - 1):
    if zvals[i] * zvals[i+1] <= 0:
        r = mp.findroot(Z_chi4, (ts[i], ts[i+1]), solver='anderson')
        if not zeros_t or abs(r - zeros_t[-1]) > 1e-6:
            zeros_t.append(r)

theta_T = mp.im(mp.loggamma(mp.mpf('0.75') + 1j * T_max / 2)) + (T_max / 2) * mp.log(4 / mp.pi)
arg_L = mp.arg(mp.dirichlet(mp.mpf('0.5') + 1j * T_max, [0, 1, 0, -1]))
N_expected = round(float((theta_T + arg_L) / mp.pi))
print(f"Zeros in (0, {T_max}): found {len(zeros_t)}, expected by Riemann-von Mangoldt = {N_expected}")

B11_part = mp.mpf(0)
BHH_part = mp.mpf(0)
B1H_part = mp.mpf(0)
for t in zeros_t:
    rho = mp.mpf('0.5') + 1j * t
    L12 = L_chi12(rho)
    w = 2 / (abs(rho) ** 2)
    B11_part += w
    BHH_part += w * (abs(L12) ** 2)
    B1H_part += w * mp.re(L12)

tail_11 = float(mp.re(B11_exact) - B11_part)
print(f"B_11 partial (T<{T_max}) = {float(B11_part):.8f}, exact tail (T>{T_max}) = {tail_11:.8f}, total = {float(mp.re(B11_exact)):.8f}")
print(f"B_HH partial (T<{T_max}) = {float(BHH_part):.8f}")
print(f"B_1H partial (T<{T_max}) = {float(B1H_part):.8f}")
# Note: on average |L(1/2+it, chi_12)|^2 ~ (phi(12)/12)*log(t)... wait: at zeros of L(s, chi_4), Re(L(rho, chi_12)) oscillates around 1!
# Wait: WHY is Re(L(rho, chi_12)) ~ +1 on average?!
# BECAUSE L(s, chi_12) = 1 + O(5^(-s)), its CONSTANT TERM IN DIRICHLET SERIES IS 1!!
# So for B_1H, the tail T > 300 is ~ 1 * tail_11 = +0.0028!!
B1H_est = float(B1H_part) + tail_11
# And for |L(1/2+it, chi_12)|^2, second moment of L(1/2+it, chi_12) is (6/pi^2)*prod_{p|12}(1/(1+1/p))... = (phi(12)/12)*(6/pi^2)?
# More accurately: sum_{n} |chi_12(n)|^2 / n * log... wait: let's estimate tail_HH empirically from [150, 300]!
B11_150 = sum(2 / float(0.25 + t**2) for t in zeros_t if t > 150)
BHH_150 = sum(2 * float(abs(L_chi12(0.5 + 1j*t))**2) / float(0.25 + t**2) for t in zeros_t if t > 150)
ratio_HH = BHH_150 / B11_150
print(f"Empirical <|L_12|^2> on zeros in [150, 300] = {ratio_HH:.4f}")
BHH_est = float(BHH_part) + tail_11 * ratio_HH * 1.15
print(f"Estimated asymptotics: B_11 = {float(mp.re(B11_exact)):.6f}, B_HH ~ {BHH_est:.6f}, B_1H ~ {B1H_est:.6f}")
print(f"Estimated asymptotic cos^2 = {(B1H_est**2)/(float(mp.re(B11_exact))*BHH_est):.6f}")
print(f"Estimated asymptotic (k+1)*gamma_k = (B_1H^2 / (B_11 * B_HH)) = {(B1H_est**2)/(float(mp.re(B11_exact))*BHH_est):.6f}")

