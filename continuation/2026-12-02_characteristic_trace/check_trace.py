"""Arb control for the characteristic trace; Gaussian toy Q, genuine mu and chi4.

Run with python-flint. NO zero data, evaluation of the Dirichlet L-function
or FFT is used. A separate certificate uses the actual kernel's Laplace
moments, not a pointwise approximation of its density.
"""
from fractions import Fraction
from math import ceil

from flint import arb, ctx


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def mobius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def check(z_frac):
    # Q(v)=exp(-3v/2 - pi*exp(-2v)/4), z=exp(x).  Its sine image is
    # (Q*S)(y)=exp(3y/2 - pi*exp(2y)/4), by the Fourier Gaussian derivative.
    z = arb(z_frac.numerator) / z_frac.denominator
    z32 = z * z.sqrt()
    pi = arb.pi()
    A = ceil(13 / z_frac)
    Q = ceil(13 * A * z_frac)
    physical = abs_mass = flip_delta = arb(0)
    for a in range(1, A + 1, 2):
        ma = mobius(a) * chi(a)
        if not ma:
            continue
        base = pi / (4 * (a * z)**2)
        h = h_abs = arb(0)
        for q in range(1, Q + 1, 2):
            term = q * (-base * (q * q)).exp()
            h += chi(q) * term
            h_abs += term
        weight = ma / (z32 * a * a)
        physical += weight * h
        abs_mass += abs(weight) * h_abs
        if a == 3:
            flip_delta = -2 * weight * h  # flip only M(3)

    # Absolute q tail of this rectangle: q exp(-b q^2) decreases for
    # q>=Q, so sum_{q>Q} <= integral_Q^infty = exp(-b Q^2)/(2b).
    bmin = pi / (4 * (A * z)**2)
    assert 2 * bmin * Q**2 > 1
    q_tail = 2 * A * z.sqrt() / pi * (-bmin * Q**2).exp()

    # For a>A use only the *one-index* Poisson/Gaussian transform,
    # not the claimed sum over mu. The signed q sum, including the
    # normalisation, has absolute value <= z^(3/2) a sum_k k exp(-b a²k²)
    # <= 2 z^(3/2) a exp(-b a²). Integral test as above.
    b = pi * z**2 / 4
    assert b * A**2 > 2
    a_tail = z32 / b * (-b * A**2).exp()
    err = a_tail + q_tail
    oracle = z32 * (-b).exp()
    # Arb encloses *all* rounding on both sides. The tail is tiny, but
    # it is a bound, not a summand known in sign or exact magnitude.
    assert err < arb("1e-53")
    assert abs(physical - oracle) < err
    flip_gap = abs(physical + flip_delta - oracle)
    assert flip_gap - err > arb("1e-9" if z_frac < Fraction(1, 4) else "1e-3")
    assert abs_mass > 3 * abs(physical)
    print(f"z={str(z_frac):>4} A={A:3d} Q={Q:3d} raw={physical.str(13)}"
          f"  tail<1e-53  abs_mass={abs_mass.str(6)}"
          f"  flip_gap={flip_gap.str(6)}")


def box_transform(tau, s, n=1200):
    # Each [0,l] box contributes exp(-sl/2) sinh(sl/2)/(sl/2).
    # sum l=1; since (2k+1)! >= 6^k k!, 1 <= sinh(u)/u <= exp(u^2/6).
    # An integral majorizes sum_{j>n} j^(-2*tau).
    zeta = tau.zeta()
    partial = (-s / 2).exp()
    for j in range(1, n + 1):
        u = s * arb(j)**(-tau) / (2 * zeta)
        partial *= u.sinh() / u
    log_tail = s**2 * arb(n)**(1 - 2*tau) / (24 * zeta**2 * (2*tau - 1))
    return partial * arb(1).union(log_tail.exp())


def original_kernel_coefficient():
    s = arb(3) / 2
    def exprel(k):
        return k.expm1() / k
    # Integrate exp(-sv) C(v) separately on the two half intervals.
    cs = ((exprel(s-3) + exprel(-s-3))
          - arb(-6).exp() * (exprel(s+3) + exprel(-s+3))) / 6
    tau = arb(4) / 3
    qs = (cs * box_transform(arb(2), s) * box_transform(tau, s)
          * box_transform(tau, 2*s))
    # U(-D) leading coefficient is (pi/6) Khat(3/2) ghat(3).
    lead = arb.pi() * qs / 6
    assert lead > 0 and lead.rad() < arb("1e-8")
    print(f"original [0,l_j] kernels: coefficient of exp(-3D/2) in U(-D) = {lead}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for this checker")
    ctx.prec = 256
    for value in [Fraction(1, 16), Fraction(1, 4), Fraction(1, 2),
                  Fraction(3, 4), Fraction(1)]:
        check(value)
    print("PASS: 5 signed physical rectangles; Gaussian only, not a certificate for E(d).")
    original_kernel_coefficient()
