"""Finite exact and Arb controls for crossed square masks. No GRH or zero input."""
from collections import Counter
from math import gcd
from flint import arb, ctx

from check_trace import box_transform, chi, mobius


def local_algebra():
    # Key e records the exponent of p in a; j records its exponent in aq.
    # All monomials have the same normalization p^(-j/2) at fixed j.
    def full(j):
        if j < 0:
            return {}
        return {0: 1, **({1: -1} if j else {})}

    def filtered(j, on):
        v = Counter()
        for k in range(max(j-1, 0)):
            for e, c in full(j-2-k).items():
                v[e+k] += c
                v[e+k+1] -= c
        return {e: (v[e] if on else full(j).get(e, 0)-v[e])
                for e in range(j+2)}

    for j in range(7):
        for k in range(7):
            for i in range(4):
                a = filtered(j, bool(i & 1))
                b = filtered(k, bool(i & 2))
                for e, ae in a.items():
                    for h, bh in b.items():
                        direct = ((full(j).get(e, 0)*full(k).get(h, 0))
                                  if i == int(j >= 2)+2*int(k >= 2) else 0)
                        assert ae*bh == direct
    # Legal output removed by the false alternative 25|q.
    assert (5*5) % 25 == 0 and 5 % 25 != 0 and full(2)[1] == -1
    print("PASS: all four real 5,13 output sectors, exponents 0..6 (exact).")


def gaussian_increment():
    # Same effective Gaussian f as in check_trace. For z=e^x the unmasked
    # derivative trace is P=z^(3/2)exp(-c z²), 2 dU/dx=P. We compare
    # U_V(log 2)-U_V(0), so no integration constant or assumed asymptotic
    # enters on either route. Physical side integrates real masked a,q terms.
    c, v = arb.pi()/4, arb(3)/4
    A, L, Z = 250, 10, 2
    raw, missing = arb(0), arb(0)
    qterms = 0
    for a in range(1, A+1, 2):
        ma = mobius(a)*chi(a)
        if not ma:
            continue
        m = 25 // gcd(a, 25)       # 25|a*q iff q=m*j; m=5 or 25
        jmax = (L*a*Z + m - 1) // m
        for j in range(1, jmax+1, 2):
            q = m*j
            w = c*q*q/(a*a)
            # Integral of z^(-3/2) exp(-w/z²) dz/(2z), for 1<=z<=2.
            integ = ((w/(Z*Z)).gamma_upper(v)-w.gamma_upper(v))/(4*w**v)
            val = ma*chi(q)*q*integ/(a*a)
            raw += val
            if q % 25:              # physical terms killed by the wrong mask
                missing += val
            qterms += 1

    # Uniform raw-cofactor j tail, integral test past L*a*Z/m.
    # For the complementary a-tail use individual Gaussian Poisson on j:
    # a-th summand becomes M(a)chi(m) z^(3/2)a/m² times
    # sum chi(k)k exp[-c(azk/m)²]. Bound sum by 2 exp[-c(az/m)²].
    b = c/(25*25)
    assert b*A*A > 2 and 2*c*L*L > 1
    j_tail = A * arb(Z).sqrt() / (2*c) * (-c*L*L).exp()
    a_tail = arb(Z)**(arb(3)/2) / b * (-b*A*A).exp()
    err_raw = arb(Z).log()/2*(j_tail+a_tail)
    assert err_raw < arb("1e-29")

    def base_incr(scale):
        w = c*scale**2
        return (w.gamma_upper(v)-(Z*Z*w).gamma_upper(v))/(4*c**v)

    p, ratio, n = arb(5), 1/arb(5).sqrt(), 8
    alt = sum(ratio**k*(base_incr(p**(k-2))-base_incr(p**k))
              for k in range(n))/p
    # Positive-frequency tail: for w>=5, w^(3/2)exp(-c w²)<=exp(-c w²/2).
    t = p**(n-2)
    err_alt = arb(Z).log()/p*ratio**n/(1-ratio)*(-c*t*t/2).exp()
    err = err_raw+err_alt
    assert err < arb("1e-29") and abs(raw-alt) < err
    # False 25|q also has a convergent cofactor tail with the same majorant
    # (m=25 for every a); its cut is the same j-domain only up to rounding.
    # Instead of assuming identical rounded cuts, test the *deleted* subsector
    # from the true rectangle: j not divisible by 5 when m=5. Its two tails
    # are bounded by the sum of true and false bounds (use absolute j tails).
    assert abs(missing) > arb("1e-4") + 3*err
    print(f"Arb Gaussian U_V(log 2)-U_V(0): {raw.str(16)}; a<=250,"
          f" {qterms} physical (a,q) terms, tail<1e-29;"
          f" wrong-25|q deletion={missing.str(9)}")


def original_means():
    s, tau = arb(1)/2, arb(4)/3
    # (-d²+9)C has three atoms, at 0 and +/-1.
    cs = (-(-3+s).expm1())*(-(-3-s).expm1())/(9-s*s)
    fhat = (cs*box_transform(arb(2), s)*box_transform(tau, s)
            *box_transform(tau, 2*s))
    mean5 = arb.pi()/2*fhat*4/(25*arb(5).log())
    c513 = mean5*12/(169*arb(13).log())
    assert mean5 > 0 and c513 > 0 and mean5.rad() < arb("1e-9")
    print(f"Original kernels, p=5 mean A: {mean5}; c_5,13: {c513}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    ctx.prec = 160
    local_algebra()
    gaussian_increment()
    original_means()
