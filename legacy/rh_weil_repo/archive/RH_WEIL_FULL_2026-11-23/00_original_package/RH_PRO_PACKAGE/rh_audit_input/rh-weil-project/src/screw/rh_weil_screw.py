r"""
rh_weil_screw.py
================
High-precision implementation of Masatoshi Suzuki's SCREW FUNCTION g_xi(t)
attached to the Riemann zeta-function.

Source (verified): M. Suzuki, "On the Hilbert space derived from the Weil
distribution", arXiv:2301.00421 (eq. (4.3) for g_xi; Cor. 4.3 for the RH
criterion); and "Aspects of the screw function ..." J. London Math. Soc. 108
(2023) 1448-1487. Framework unifying Yoshida/Bombieri/Connes-Consani/CCM:
"Weil's quadratic form via the screw function", arXiv:2606.09096 (Jun 2026).

WHY THIS MATTERS HERE
---------------------
The finite-matrix variational route (Hellmann-Feynman / second variation on the
Galerkin Weil matrix) is structurally stuck: the zero-encoding ground "state" is
a DEGENERATE CLUSTER (multiplicity ~ #captured zeros, grows with the cutoff;
within-cluster gap ~ 0), so a simple-branch analysis is impossible, and "compactness
of xi_T in a fixed Hilbert space" is ill-posed because the relevant family lives on
growing domains.  The screw function fixes exactly this: it renders the (distributional)
Weil quadratic form as a CONTINUOUS function of one real variable t, with no basis,
no truncation degeneracy, and no spectral gap to control.

TWO EXPRESSIONS FOR THE SAME OBJECT
-----------------------------------
  ARITHMETIC (unconditional, eq 4.3): primes + archimedean + elementary, NO zeros.
  ZERO SIDE :  -g_xi(t) = 2 * sum_{k>=1} (1 - cos(gamma_k t)) / gamma_k^2 .
They are equal by Weil's explicit formula (validated non-circularly below).

RH CRITERION (Suzuki, Cor. 4.3, unconditional)
----------------------------------------------
  RH  <=>  -g_xi(t) >= 0  for all t >= t0  (some t0 >= 0).
Since -g_xi is computed here from the ARITHMETIC side (primes only), this is a
continuous, refutable, non-circular RH test: a single t with -g_xi(t) < 0 would
disprove RH.  Numerically -g_xi stays positive (it oscillates around the constant
2*sum 1/gamma^2 ~ 0.046 and dips toward 0 but not below).  Proving it stays >= 0
for all t IS the open (RH) content -- this code does not close it.

Usage:
    python3 rh_weil_screw.py
"""
import mpmath

Q = mpmath.mpf(1) / 4


def _prime_powers(Nmax):
    """List of (prime power n, log p) for all prime powers 2 <= n <= Nmax."""
    if Nmax < 2:
        return []
    sieve = [True] * (Nmax + 1)
    sieve[0] = sieve[1] = False
    for p in range(2, int(Nmax**0.5) + 1):
        if sieve[p]:
            for r in range(p * p, Nmax + 1, p):
                sieve[r] = False
    out = []
    for p in range(2, Nmax + 1):
        if sieve[p]:
            lp = mpmath.log(p)
            pk = p
            while pk <= Nmax:
                out.append((mpmath.mpf(pk), lp))
                pk *= p
    return out


def g_arith(t, pplist=None):
    """Suzuki's screw function g_xi(t) from the arithmetic side (eq 4.3),
    unconditional (uses no zeros). t >= 0; g_xi is even."""
    t = mpmath.mpf(t)
    term1 = -4 * (mpmath.e**(t / 2) + mpmath.e**(-t / 2) - 2)
    Nmax = int(mpmath.floor(mpmath.e**t + mpmath.mpf('1e-12')))
    if pplist is None:
        pplist = _prime_powers(Nmax)
    s = mpmath.mpf(0)
    for n, lp in pplist:
        if n <= Nmax:
            s += lp / mpmath.sqrt(n) * (t - mpmath.log(n))
    term3 = -(t / 2) * (mpmath.digamma(Q) - mpmath.log(mpmath.pi))
    term4 = -Q * (mpmath.polygamma(1, Q)
                  - mpmath.e**(-t / 2) * mpmath.lerchphi(mpmath.e**(-2 * t), 2, Q))
    return term1 + s + term3 + term4


def neg_g_zeros(t, gammas):
    """Zero side:  -g_xi(t) = 2 * sum (1 - cos(gamma_k t)) / gamma_k^2 ."""
    t = mpmath.mpf(t)
    s = mpmath.mpf(0)
    for g in gammas:
        s += (1 - mpmath.cos(g * t)) / g**2
    return 2 * s


if __name__ == "__main__":
    mpmath.mp.dps = 25
    print(f"g_arith(0) = {mpmath.nstr(g_arith(0), 5)}  (should be 0)")

    K = 150
    gammas = [mpmath.im(mpmath.zetazero(k)) for k in range(1, K + 1)]
    print("\nNon-circular check: arithmetic -g(t) vs zero side (K=150); "
          "residual = positive zero-tail (~t-independent):")
    for t in [1, 2, 3, 4, 5]:
        ga = -g_arith(t)
        zs = neg_g_zeros(t, gammas)
        print(f"  t={t}:  -g_arith={mpmath.nstr(ga,9)}   zero-side={mpmath.nstr(zs,9)}"
              f"   residual={mpmath.nstr(ga-zs,3)}")

    print("\nRH criterion  -g_xi(t) >= 0  (arithmetic side, unconditional):")
    pp = _prime_powers(int(mpmath.floor(mpmath.e**mpmath.mpf(10))))
    vals = [(-g_arith(mpmath.mpf(i) * mpmath.mpf('0.1'), pp)) for i in range(1, 101)]
    mn = min(vals)
    print(f"  t in [0.1, 10], step 0.1:  min(-g) = {mpmath.nstr(mn,6)}   "
          f"all >= 0: {all(v >= 0 for v in vals)}")
