import mpmath as mp

mp.mp.dps = 30

# 1. Exact B_11 at s = 1 (using dirichlet ONLY at s = 1)
Lp1 = mp.diff(lambda s: mp.dirichlet(s, [0, 1, 0, -1]), mp.mpf(1))
B11_exact = 2 * (mp.log(2) - mp.log(mp.pi)/2 - mp.euler/2 + Lp1 / (mp.pi / 4))
print("Exact B_11 = sum_{rho} 1/|rho|^2 =", mp.nstr(B11_exact, 25))

# Fast Hurwitz for t > 0:
mp.mp.dps = 18
def L_chi4(s):
    return mp.power(4, -s) * (mp.hurwitz(s, mp.mpf('0.25')) - mp.hurwitz(s, mp.mpf('0.75')))

def L_chi12(s):
    return mp.power(12, -s) * (
        mp.hurwitz(s, mp.mpf(1)/12)
        - mp.hurwitz(s, mp.mpf(5)/12)
        - mp.hurwitz(s, mp.mpf(7)/12)
        + mp.hurwitz(s, mp.mpf(11)/12)
    )

def Z_chi4(t):
    s = mp.mpf('0.5') + 1j * t
    return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * L_chi4(s))

T_max = 150
step = mp.mpf('0.2')
ts = [mp.mpf(k) * step for k in range(1, int(T_max / step) + 1)]
zvals = [Z_chi4(t) for t in ts]
zeros_t = []
for i in range(len(ts) - 1):
    if zvals[i] * zvals[i+1] <= 0:
        r = mp.findroot(Z_chi4, (ts[i], ts[i+1]), solver='anderson')
        if not zeros_t or abs(r - zeros_t[-1]) > 1e-6:
            zeros_t.append(r)

theta_T = mp.im(mp.loggamma(mp.mpf('0.75') + 1j * T_max / 2)) + (T_max / 2) * mp.log(4 / mp.pi)
arg_L = mp.arg(L_chi4(mp.mpf('0.5') + 1j * T_max))
N_expected = round(float((theta_T + arg_L) / mp.pi))
print(f"Zeros in (0, {T_max}): found {len(zeros_t)}, expected by Riemann-von Mangoldt = {N_expected}")

B11_part = sum(2 / (abs(0.5 + 1j*t)**2) for t in zeros_t)
BHH_part = sum(2 * (abs(L_chi12(0.5 + 1j*t))**2) / (abs(0.5 + 1j*t)**2) for t in zeros_t)
B1H_part = sum(2 * mp.re(L_chi12(0.5 + 1j*t)) / (abs(0.5 + 1j*t)**2) for t in zeros_t)

tail_11 = float(B11_exact - B11_part)
print(f"B_11: partial={float(B11_part):.8f}, exact_tail={tail_11:.8f}, EXACT_TOTAL={float(B11_exact):.8f}")
print(f"B_HH: partial={float(BHH_part):.8f}")
print(f"B_1H: partial={float(B1H_part):.8f}")

# 2. Blaschke Null Twin verification at rho_0 = 0.75 (lambda_0 = (1 - 0.75)/0.75 = 1/3):
# Verify U_{rho_0} in L^2(0, 1) explicitly:
# For f in L^2(0, 1), (U_{rho_0} f)(x) = f(x) - (2*rho_0 - 1) * x^(rho_0 - 1) * int_x^1 y^(-rho_0) f(y) dy ?
# Let's check Mellin transform of T f(x) = f(x) - (2*rho_0 - 1) * x^(rho_0 - 1) * int_x^1 y^(-rho_0) f(y) dy?
# Wait: int_0^1 x^(s-1) [x^(rho_0 - 1) int_x^1 y^(-rho_0) f(y) dy] dx
# = int_0^1 y^(-rho_0) f(y) (int_0^y x^(s + rho_0 - 2) dx) dy = 1/(s + rho_0 - 1) * int_0^1 f(y) y^(s-1) dy!
# YES!! CHECK THAT!
# M(T f)(s) = (1 - (2*rho_0 - 1)/(s + rho_0 - 1)) M(f)(s) = ((s - rho_0)/(s + rho_0 - 1)) M(f)(s) = b_{rho_0}(s) M(f)(s)!!
# Let's verify unitarity <T f, T g> = <f, g> and <1, T f> = ((1 - rho_0)/rho_0) <1, f> by numerical quadrature on (0, 1)!
rho0 = mp.mpf('0.75')
lam0 = (1 - rho0) / rho0  # = 1/3

def Tf(f, x):
    return f(x) - (2*rho0 - 1) * (x ** (rho0 - 1)) * mp.quad(lambda y: (y ** (-rho0)) * f(y), [x, 1])

f1 = lambda x: x ** 2
f2 = lambda x: x
lhs_gram = mp.quad(lambda x: Tf(f1, x) * Tf(f2, x), [0, 1])
rhs_gram = mp.quad(lambda x: f1(x) * f2(x), [0, 1])
lhs_one = mp.quad(lambda x: 1 * Tf(f1, x), [0, 1])
rhs_one = lam0 * mp.quad(lambda x: 1 * f1(x), [0, 1])
phi_rho0 = lambda x: mp.sqrt(2*rho0 - 1) * (x ** (rho0 - 1))
orth_check = mp.quad(lambda x: phi_rho0(x) * Tf(f1, x), [0, 1])
print(f"Blaschke operator T_rho0 check: |<Tf1,Tf2> - <f1,f2>| = {float(abs(lhs_gram - rhs_gram)):.2e}")
print(f"Blaschke pairing <1, Tf1> - lam0*<1, f1>              = {float(abs(lhs_one - rhs_one)):.2e}")
print(f"Orthogonality <phi_rho0, Tf1>                         = {float(abs(orth_check)):.2e}")

