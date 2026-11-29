import mpmath as mp

mp.mp.dps = 30

def L_chi4(s):
    return mp.power(4, -s) * (mp.hurwitz(s, mp.mpf('0.25')) - mp.hurwitz(s, mp.mpf('0.75')))

def xi_chi4(s):
    return mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * L_chi4(s)

# Compute sum_{rho} 1/|rho|^2 = 2 * xi'(1)/xi(1)
val_sum_inv_rho2 = 2 * mp.diff(xi_chi4, mp.mpf(1)) / xi_chi4(mp.mpf(1))
print("sum_{beta(rho)=0} 1/|rho|^2 =", float(mp.re(val_sum_inv_rho2)))

# Wait: what WAS Baez-Duarte-Balazard-Landreau-Saias (2000) & Burnol (2002) exact formula?
# In BDBLS (2000) for zeta(s): liminf (log Lambda) D(Lambda)^2 >= sum_{rho} mult(rho)^? / |rho|^2, and under RH + simple zeros:
# lim_{Lambda -> infty} (log Lambda) D(Lambda)^2 = sum_{rho} 1 / |rho|^2 = 2 + gamma - log(4*pi) = 0.04619141793!
# WHY? Because at each simple zero rho of B(s), in H^2(Pi_+), ANY f in H^2(Pi_+) has:
# Notice: if B(s) = b_rho(s) * B_rho(s) where b_rho(s) = (s - rho)/(s - (1 - rho)) = (s - rho)/(s + conj(rho) - 1) is the single Blaschke factor?!
# WAIT A SECOND! On Re(s) > 1/2, a zero ON THE BOUNDARY Re(rho) = 1/2 does NOT have a Blaschke factor, it has the local inner/singular weight |s - rho|^2!
# Specifically, near s = rho = 1/2 + i*gamma, g(s) = F(s)*B(s) has:
# ||g||_{H^2}^2 >= int_{|t - gamma| < delta} |F(1/2+it)|^2 |B'(rho)|^2 (t - gamma)^2 dt / (2*pi)!
# YES!! Look at that weight: |B'(rho)|^2 (t - gamma)^2!
# Minimize int_{-delta}^{delta} |f(rho) - F(1/2+it)*B'(rho)*i*(t-gamma)|^2 dt / (2*pi) subject to F in PW_{[0, log N]}!
# Change variables F_tilde(s) = B'(rho) * F(s)! Since B'(rho) is a NONZERO CONSTANT, {B'(rho) * F : F in PW_{[0, log N]}} IS THE EXACT SAME SPACE PW_{[0, log N]}!!
# SO B'(rho) COMPLETELY CANCELS OUT OF THE LOCAL EXTREMAL PROBLEM AT EACH ZERO rho!!
# AND FOR ANY TWO FUNCTIONS f, g in H^2(Pi_+) that are continuous at s = rho, the local contribution at rho to (log N) * <(I - P_{[1/N,1]}) f, (I - P_{[1/N,1]}) g> IS PROPORTIONAL TO:
# f_hat(rho) * conj(g_hat(rho)) !! NOT divided by |B'(rho)|^2!!

# LET'S TEST THIS RIGHT NOW!!
# For f = 1: f_hat(rho) = 1 / rho -> |f_hat(rho)|^2 = 1 / |rho|^2!
# For g = H_12: g_hat(rho) = L(rho, chi_12) / rho -> |g_hat(rho)|^2 = |L(rho, chi_12)|^2 / |rho|^2!
# Cross term: f_hat(rho) * conj(g_hat(rho)) = conj(L(rho, chi_12)) / |rho|^2!

def L_chi12(s):
    return mp.power(12, -s) * (
        mp.hurwitz(s, mp.mpf(1)/12)
        - mp.hurwitz(s, mp.mpf(5)/12)
        - mp.hurwitz(s, mp.mpf(7)/12)
        + mp.hurwitz(s, mp.mpf(11)/12)
    )

def Z_chi4(t):
    s = mp.mpf('0.5') + 1j * t
    return mp.re(xi_chi4(s))

# Find zeros up to t = 200
ts = [mp.mpf(k) * mp.mpf('0.2') for k in range(1, 1000)]
zvals = [Z_chi4(t) for t in ts]
zeros_t = []
for i in range(len(ts) - 1):
    if zvals[i] * zvals[i+1] < 0:
        zeros_t.append(mp.findroot(Z_chi4, (ts[i], ts[i+1]), solver='anderson'))

B_11 = mp.mpf(0)
B_HH = mp.mpf(0)
B_1H = mp.mpf(0)
for t in zeros_t:
    rho = mp.mpf('0.5') + 1j * t
    L12 = L_chi12(rho)
    w = 2 / (abs(rho) ** 2)
    B_11 += w
    B_HH += w * (abs(L12) ** 2)
    B_1H += w * mp.re(L12)

print(f"From {len(zeros_t)} pairs of zeros up to t=200:")
print(f"B_11 (partial) = {float(B_11):.8f} (exact total = {float(mp.re(val_sum_inv_rho2)):.8f})")
print(f"B_HH (partial) = {float(B_HH):.8f}")
print(f"B_1H (partial) = {float(B_1H):.8f}")
print(f"True Burnol asymptotic cos^2(q_k, r_k) = B_1H^2 / (B_11 * B_HH) = {float((B_1H**2)/(B_11*B_HH)):.8f}")

# Compare (log N_k) * delta_k, eps_k, eta_k from task-36 at k = 0..10!
data = [
    (3,    0.057231177329740, 0.327775489212739, 0.051967071215782),
    (6,    0.051232139665724, 0.214316237066241, 0.056229666186349),
    (12,   0.047326544239704, 0.168559045456585, 0.055154017086704),
    (24,   0.042349829800865, 0.136450350760163, 0.051116085802169),
    (48,   0.036790969381017, 0.107773631792445, 0.042643649385510),
    (96,   0.033529855862875, 0.097747683480438, 0.039844800831954),
    (192,  0.028630221775391, 0.090378039636432, 0.035919050547457),
    (384,  0.025870077472534, 0.075356047372625, 0.030740693026691),
    (768,  0.023443801368501, 0.065246249735681, 0.027456091799858),
    (1536, 0.020368577868544, 0.059405850749293, 0.023908290072519),
    (3072, 0.018453975771654, 0.052801275734866, 0.021010868646614),
]
import math
print("\nComparison of (log N) * (delta_k, eps_k, eta_k) vs Burnol (B_11, B_HH, B_1H):")
for N, d, e, et in data:
    lnN = math.log(N)
    print(f"N={N:4d} (lnN={lnN:5.2f}): lnN*delta={lnN*d:.6f}, lnN*eps={lnN*e:.6f}, lnN*eta={lnN*et:.6f}, cos2={(et*et)/(d*e):.6f}")

