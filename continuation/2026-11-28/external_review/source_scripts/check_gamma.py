import mpmath as mp
import numpy as np
import time

mp.mp.dps = 40

def phi_exact(p, q):
    """
    Compute int_1^infty S(u) S((p/q)*u) du / u^2 for integers p >= q >= 1.
    S(u) has period 4: S(u) = 1 on [4m+1, 4m+3), 0 otherwise (for u >= 0).
    Let u = q * t? Better: let v = p * u, no: on intervals of length 1/q, (p/q)*u changes integer part only at integer/p!
    Wait: S(u) jumps at odd integers. S((p/q)*u) jumps when (p/q)*u is an odd integer, i.e., u = q*(2m+1)/p.
    Actually, let w = p * u (if we divide by gcd(p, q) first).
    Even simpler: period of u -> S(u) * S((p/q)*u):
    Write p/q in lowest terms. S(u) has period 4. S((p/q)*u) has period 4*q / gcd(p, 4*q)? Wait: u -> (p/q)*(u + 4*q) = (p/q)*u + 4*p, and since p is integer, 4*p is a multiple of 4, which is a period of S!
    So T = 4 * q is ALWAYS a period of f(u) = S(u) * S((p/q)*u) for u >= 0!
    """
    from math import gcd
    g = gcd(p, q)
    p //= g
    q //= g
    # Period T = 4 * q. Work in integer grid z = p * u: u = z / p, period in z is 4 * p * q.
    # S(z/p) = 1 iff floor(z/p) % 4 in (1, 2) iff (z // p) % 4 in (1, 2)
    # S(z/q) = 1 iff (z // q) % 4 in (1, 2) (since (p/q)*u = (p/q)*(z/p) = z/q!)
    # WAIT: look how clean z = p * u is!
    # u >= 1 <=> z >= p. Period in z is L = 4 * p * q!
    # Wait: if p*q is large (e.g. N=384 -> p*q ~ 1.5e5), looping 4*p*q per pair would be slow!
    # Wait: can we compute Phi(p/q) MUCH faster?!
    pass

# WAIT: Let's derive a FAST formula for <G_a, G_b> and <G_a, H_12>!
# Notice: S(u) = sum_{n <= u} chi_4(n).
# What is int_0^1 G_a(x) G_b(x) dx = int_0^{min(a,b)} S(a/x) S(b/x) dx?!
# Use Abel summation / jump representation!
# G_a(x) = sum_{n >= 1, n <= a/x} chi_4(n) = sum_{n=1}^infty chi_4(n) * 1_{x <= a/n}!!
# WAIT A SECOND! DOES THAT SERIES CONVERGE?!
# Group in pairs! S(u) = sum_{m=0}^infty 1_{[4m+1, 4m+3)}(u)!
# YES!! G_a(x) = sum_{m=0}^infty 1_{(a/(4m+3), a/(4m+1)]}(x)!!
# Wait: that's disjoint intervals! Look how fast we can check small k first by exact rational interval intersection or fast summation!

def intervals_S_inv(a, u_max=None):
    # G_a(x) = 1 on union_{m>=0} (a/(4m+3), a/(4m+1)] subset (0, a]
    pass

# Wait: for p, q coprime, f(u) = S(u) S(p*u/q) has period 4*q, and INSIDE [1, 1 + 4*q), how many jumps does it have?!
# S(u) jumps at odd integers: 2*q jumps per period 4*q!
# S(p*u/q) jumps when p*u/q is an odd integer, i.e. u = q*(2k+1)/p: 2*p jumps per period 4*q!
# Total jumps in ONE period of length T = 4*q is AT MOST 2*p + 2*q <= 4*N!!
# NOT 4*p*q, ONLY 2*(p + q) JUMPS!!
# Let's verify that!

from math import gcd, floor

def phi_fast_mp(p, q):
    # p >= q >= 1
    g = gcd(p, q)
    p //= g
    q //= g
    T = 4 * q
    # Jumps of S(u) in [1, 1 + T]: odd integers in (1, 1 + T)
    # Work with exact numerators over p: u = num / p, so 1 <= u <= 1 + T <=> p <= num <= p*(1 + T).
    events = set()
    events.add(p)
    events.add(p * (1 + T))
    # Odd integers m in (1, 1 + T): m = 3, 5, ..., 1 + T - 1 (since T = 4*q is even, 1+T is odd! Include 1+T already)
    for m in range(3, 1 + T, 2):
        events.add(m * p)
    # Jumps of S(p*u/q): p*u/q = odd integer k <=> num / q = k <=> num = k * q!
    # Range: p < k * q < p * (1 + T)
    k_start = (p // q) + 1
    if k_start % 2 == 0:
        k_start += 1
    k_end = p * (1 + T) // q
    for k in range(k_start, k_end + 1, 2):
        val = k * q
        if p < val < p * (1 + T):
            events.add(val)
    pts = sorted(events)
    # On each interval (pts[i]/p, pts[i+1]/p), both S(u) and S(p*u/q) are constant!
    # Check midpoint in 2*num: mid_2p = pts[i] + pts[i+1] represents u = mid_2p / (2*p)
    # floor(u) = mid_2p // (2*p); floor(p*u/q) = mid_2p // (2*q)
    total = mp.mpf(0)
    mp_T = mp.mpf(T)
    mp_pT = mp.mpf(p * T)
    for i in range(len(pts) - 1):
        a_num, b_num = pts[i], pts[i+1]
        mid = a_num + b_num
        s1 = (mid // (2 * p)) % 4
        if s1 not in (1, 2):
            continue
        s2 = (mid // (2 * q)) % 4
        if s2 not in (1, 2):
            continue
        # sum_{k=0}^infty (1/(u_a + k*T) - 1/(u_b + k*T)) = (1/T) * (psi(u_b/T) - psi(u_a/T))
        total += mp.digamma(mp.mpf(b_num) / mp_pT) - mp.digamma(mp.mpf(a_num) / mp_pT)
    return total / mp_T

def pair_G_H12_mp(j, N):
    """
    <G_{j/N}, H_12> = (j/N) * int_1^infty S(u) T_12((N/j)*u) du / u^2.
    Let p = N, q = j (so p >= q >= 1). Divide by gcd.
    S(u) has period 4; T_12((p/q)*u) has period 12*q (since (p/q)*(u + 12*q) = (p/q)*u + 12*p).
    Period T = 12 * q!
    T_12(v) = +1 if floor(v)%12 in (1,2,3,4), -1 if floor(v)%12 in (7,8,9,10), 0 otherwise!
    Jumps of T_12(v) occur ONLY at v = 1, 5, 7, 11 (mod 12)!
    """
    g = gcd(N, j)
    p = N // g
    q = j // g
    T = 12 * q
    events = set()
    events.add(p)
    events.add(p * (1 + T))
    for m in range(3, 1 + T, 2):
        events.add(m * p)
    # Jumps of T_12(p*u/q) at p*u/q = k with k % 12 in (1, 5, 7, 11), i.e., gcd(k, 6) == 1!
    k_min = (p // q) + 1
    k_max = (p * (1 + T)) // q
    for k in range(k_min, k_max + 1):
        if k % 2 == 1 and k % 3 != 0:
            val = k * q
            if p < val < p * (1 + T):
                events.add(val)
    pts = sorted(events)
    total = mp.mpf(0)
    mp_T = mp.mpf(T)
    mp_pT = mp.mpf(p * T)
    for i in range(len(pts) - 1):
        a_num, b_num = pts[i], pts[i+1]
        mid = a_num + b_num
        s1 = (mid // (2 * p)) % 4
        if s1 not in (1, 2):
            continue
        t_mod = (mid // (2 * q)) % 12
        if t_mod in (1, 2, 3, 4):
            val_t = 1
        elif t_mod in (7, 8, 9, 10):
            val_t = -1
        else:
            continue
        term = mp.digamma(mp.mpf(b_num) / mp_pT) - mp.digamma(mp.mpf(a_num) / mp_pT)
        if val_t == 1:
            total += term
        else:
            total -= term
    return (mp.mpf(j) / mp.mpf(N)) * (total / mp_T)

# Sanity check against direct numerical quadrature / series for small cases!
print("Testing formulas...")
# Check <G_1, G_1> = int_0^1 S(1/x)^2 dx = int_1^infty S(u)^2 du/u^2 = (1 - 1/3) + (1/5 - 1/7) + ... = pi/4!
print("phi(1,1) =", phi_fast_mp(1, 1), "vs pi/4 =", mp.pi / 4)
# Check <G_1, H_12>: int_1^infty S(u) T_12(u) du/u^2
# Let's check period 12 manually:
# u in [1,3): S=1, T=1 -> + (1 - 1/3)
# u in [3,5): S=0
# u in [5,7): S=1, T=0 -> 0!
# u in [7,9): S=0
# u in [9,11): S=1, T=-1 -> - (1/9 - 1/11)
# u in [11,13): S=0
manual_G1_H12 = sum((mp.mpf(1)/(12*m+1) - mp.mpf(1)/(12*m+3) - mp.mpf(1)/(12*m+9) + mp.mpf(1)/(12*m+11)) for m in range(5000))
print("pair_G_H12(1,1) =", pair_G_H12_mp(1, 1), "vs manual ~", manual_G1_H12)

# Now compute delta_k, epsilon_k, eta_k, gamma_k for k = 0, 1, 2, 3, 4!
norm1_sq = mp.mpf(1)
normH12_sq = mp.pi / (2 * mp.sqrt(3))
inner_1_H12 = mp.log(2 + mp.sqrt(3)) / mp.sqrt(3)

phi_cache = {}
def get_phi(p, q):
    g = gcd(p, q)
    key = (p // g, q // g)
    if key not in phi_cache:
        phi_cache[key] = phi_fast_mp(key[0], key[1])
    return phi_cache[key]

h12_cache = {}
def get_h12(j, N):
    g = gcd(j, N)
    key = (j // g, N // g)
    if key not in h12_cache:
        h12_cache[key] = pair_G_H12_mp(key[0], key[1])
    return h12_cache[key]

results = []
for k in range(5):
    t0 = time.time()
    N = 3 * (2 ** k)
    # Build Gram matrix M of size N x N
    M = mp.matrix(N, N)
    v1 = mp.matrix(N, 1)
    vH = mp.matrix(N, 1)
    for j in range(1, N + 1):
        v1[j-1] = (mp.pi / 4) * mp.mpf(j) / mp.mpf(N)
        vH[j-1] = get_h12(j, N)
        for l in range(j, N + 1):
            val = (mp.mpf(j) / mp.mpf(N)) * get_phi(l, j)
            M[j-1, l-1] = val
            M[l-1, j-1] = val
    # Solve M * c1 = v1 and M * cH = vH
    c1 = mp.lu_solve(M, v1)
    cH = mp.lu_solve(M, vH)
    proj1_sq = (v1.T * c1)[0]
    projH_sq = (vH.T * cH)[0]
    proj_1_H = (v1.T * cH)[0]
    delta_k = norm1_sq - proj1_sq
    eps_k = normH12_sq - projH_sq
    eta_k = inner_1_H12 - proj_1_H
    dt = time.time() - t0
    results.append((k, N, delta_k, eps_k, eta_k))
    print(f"k={k}, N={N} ({dt:.2f}s): delta_k={mp.nstr(delta_k, 12)}, eps_k={mp.nstr(eps_k, 12)}, eta_k={mp.nstr(eta_k, 12)}")

print("\nGamma_k table:")
gammas = []
for k in range(len(results) - 1):
    _, N, d_k, e_k, et_k = results[k]
    _, N_next, d_next, e_next, et_next = results[k+1]
    dh_sq = e_k - e_next
    dqh = et_k - et_next
    gamma_k = (dqh ** 2) / (d_k * dh_sq)
    total_drop_ratio = (d_k - d_next) / d_k
    gammas.append(gamma_k)
    print(f"k={k} (N={N}->{N_next}): ||h_k||^2={mp.nstr(dh_sq, 10)}, <q_k,h_k>={mp.nstr(dqh, 10)}, gamma_k={mp.nstr(gamma_k, 10)}, (k+1)*gamma_k={mp.nstr((k+1)*gamma_k, 8)}, total_step_drop=(d_k-d_{{k+1}})/d_k={mp.nstr(total_drop_ratio, 8)}")

