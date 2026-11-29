"""Interval certificate for an obstruction at c=48, character chi_4.

The decimal polynomial coefficients in torus_obstruction_c48_K105.json
are treated as EXACT rational numbers, not as certified PSWF values.
An independent differential residual and a Schur-complement inertia bound
then certify proximity to the lowest odd eigenfunction of
H = -d/dx ((1-x*x) d/dx) + (24*pi)^2*x*x on [-1,1].

The accompanying report supplies the analytic proof connecting the
certified negative torus value to nonreal zeros of the sharply cut off
arithmetic image. No assumption on the Riemann hypothesis is used.
"""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import json
import time
import mpmath as mp

OUT = Path(__file__).resolve().parent


def certify(dps=400):
    started = time.monotonic()
    mp.iv.dps = dps
    mp.mp.dps = 60  # Only for compact human-readable output, never assertions.
    iv = mp.iv
    source = OUT / 'torus_obstruction_c48_K105.json'
    raw = json.loads(source.read_text())
    assert (raw['c'], raw['q'], raw['K']) == (48, 4, 105)
    exact = [Fraction(s) for s in raw['coeff']]

    def rational(f):
        return iv.mpf(f.numerator) / iv.mpf(f.denominator)

    coeff = [rational(f) for f in exact]
    assert len(coeff) == 210 and all(exact[j] == 0 for j in range(0, 210, 2))

    def integrate_product(p, q):
        # Integral over [-1,1]; all inputs are odd polynomials here.
        return iv.fsum(2 * p[i] * q[j] / (i+j+1)
                       for i in range(1, len(p), 2)
                       for j in range(1, len(q), 2))

    def value(p, x):
        y = iv.mpf(0)
        for v in reversed(p):
            y = y*x + v
        return y

    def bracket(x):
        # Exact binary endpoints converted by interval formatting, which
        # retains outward endpoint bounds at the current interval precision.
        return str(x)

    chi = lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0
    b2 = 576 * iv.pi**2
    # An exact rational spectral parameter obtained from the x coefficient
    # of the differential equation. It need not be an eigenvalue.
    e_exact = Fraction(2) - 6*exact[3]/exact[1]
    e = rational(e_exact)
    assert e > 224 and e < 225
    norm2 = integrate_product(coeff, coeff)
    assert norm2 > iv.mpf('0.999') and norm2 < iv.mpf('1.001')
    residual = [iv.mpf(0)] * (len(coeff)+2)
    for j, v in enumerate(coeff):
        residual[j] += (j*(j+1)-e)*v
        if j >= 2:
            residual[j-2] -= j*(j-1)*v
        residual[j+2] += b2*v
    residual2 = integrate_product(residual, residual) / norm2
    # This generous exact threshold avoids reporting unjustified decimal
    # precision for a norm obtained by cancellation of polynomial terms.
    assert residual2 < iv.mpf('1e-160')
    r_bound = iv.mpf('1e-80')

    # Certify that the full infinite odd operator has exactly one
    # eigenvalue below 400. Its tail D is >= 211*212, and its rank-one
    # coupling has squared norm beta2. The Schur correction is < 50.
    K = 105
    link = lambda l: iv.mpf(l+1)/iv.sqrt((2*l+1)*(2*l+3))
    beta2 = (b2*link(2*K-1)*link(2*K))**2
    tail_floor = (2*K+1)*(2*K+2)
    tau = beta2/(tail_floor-400)
    assert tau < 50
    pivots = []
    negative_count = 0
    for k in range(K):
        l = 2*k+1
        p = l*(l+1) + b2*(link(l)**2+link(l-1)**2) - 450
        if k:
            old_l = 2*(k-1)+1
            off = b2*link(old_l)*link(old_l+1)
            p -= off**2/pivots[-1]
        assert p < 0 or p > 0, 'An interval pivot contains zero.'
        if p < 0:
            negative_count += 1
        pivots.append(p)
    assert negative_count == 1

    # The Rayleigh quotient of the normalized polynomial is < 400,
    # since |<Hu,u>-e| <= ||(H-e)u||. Therefore a ground state exists
    # below 400, and the rest of the spectrum is >= 400.
    assert e + r_bound < 400
    delta2 = iv.sqrt(2)*r_bound/(400-e)
    # The Legendre graph norm controls uniform norm with constant <= 1:
    # sum_l (2l+1)/(2*(1+l(l+1))^2) <= 1.
    uniform_bound = (1+e+b2)*delta2+2*r_bound
    assert uniform_bound < iv.mpf('1e-77')

    norm = iv.sqrt(norm2)
    u = [v/norm for v in coeff]
    u1 = value(u, iv.mpf(1))
    numerator = iv.fsum(chi(n)*value(u, iv.mpf(n)/48)
                        for n in range(1,49) if chi(n))
    alpha_polynomial = numerator/(iv.sqrt(48)*u1)
    # The true normalized lowest odd eigenfunction is uniformly within
    # 10^-77 after choosing its sign to agree with u.
    eta = iv.mpf(['-1e-77','1e-77'])
    psi1 = u1+eta
    assert psi1 > 0
    alpha_true = (numerator+24*eta)/(iv.sqrt(48)*psi1)
    assert alpha_true > iv.mpf('1.029') and alpha_true < iv.mpf('1.031')

    def sigma(n):
        ans = 1
        for p in range(3, n+1, 2):
            while n % p == 0:
                n //= p
                if p != 3:
                    ans = -ans
        assert n == 1
        return ans

    a = iv.log(48)/2
    B = iv.fsum(sigma(n)/iv.sqrt(n) for n in range(1,49,2))
    C = iv.fsum(sigma(n)*(a-iv.log(n))**2/iv.sqrt(n)
                for n in range(1,49,2))
    S = alpha_true+B
    T = alpha_true*a*a+C
    torus = S*T
    assert S < 0 and T > 0
    assert torus > iv.mpf('-1.886') and torus < iv.mpf('-1.884')

    # A second, simpler phase choice gives an explicit pair of limiting
    # zeros INSIDE |Im z| < 1/2. Use sigma(p)=-1 at every odd prime.
    # The phases of x*log(p), modulo 4*pi, are pi/4 at p=2,
    # pi at p=1 mod 4, and 0 at p=3 mod 4.
    def liouville_odd(n):
        ans = 1
        for p in range(3, n+1, 2):
            while n % p == 0:
                n //= p
                ans = -ans
        assert n == 1
        return ans

    cosh = lambda x: (iv.exp(x)+iv.exp(-x))/2
    sinh = lambda x: (iv.exp(x)-iv.exp(-x))/2

    def limit_at_iy(y, derivative=False):
        if derivative:
            return alpha_true*a*sinh(a*y)+iv.fsum(
                liouville_odd(n)*(a-iv.log(n))*sinh((a-iv.log(n))*y)/iv.sqrt(n)
                for n in range(1,49,2))
        return alpha_true*cosh(a*y)+iv.fsum(
            liouville_odd(n)*cosh((a-iv.log(n))*y)/iv.sqrt(n)
            for n in range(1,49,2))

    root_lower, root_upper = '0.4204', '0.4205'
    g_lower = limit_at_iy(iv.mpf(root_lower))
    g_upper = limit_at_iy(iv.mpf(root_upper))
    derivative_interval = limit_at_iy(iv.mpf([root_lower,root_upper]), True)
    assert g_lower < 0 and g_upper > 0 and derivative_interval > 2
    critical_strip_certificate = dict(
        signs_at_odd_primes='all -1 (Liouville sign)',
        target_phases_modulo_4pi={
            '2':'pi/4', 'odd prime = 1 mod 4':'pi', 'odd prime = 3 mod 4':'0'},
        limit_at_zero=bracket(limit_at_iy(iv.mpf(0))),
        limit_at_i_half=bracket(limit_at_iy(iv.mpf('0.5'))),
        imaginary_root_enclosure=[root_lower,root_upper],
        value_at_lower=bracket(g_lower), value_at_upper=bracket(g_upper),
        derivative_on_interval=bracket(derivative_interval),
        conclusion='The proof by Kronecker and Hurwitz gives infinitely many '
                   'nonreal zeros of the exact arithmetic transform, with '
                   'imaginary parts tending to +/- y_star, '
                   '0.4204 < y_star < 0.4205. Their real parts are unbounded.')

    result = dict(
        status='PASS', interval_decimal_precision=dps,
        coefficient_source=source.name,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        exact_spectral_parameter=str(e_exact),
        polynomial_norm_squared=bracket(norm2),
        differential_residual_norm_squared=bracket(residual2),
        certified_residual_norm_upper='1e-80',
        schur_correction_upper_interval=bracket(tau),
        inertia_shift=450, negative_pivots=negative_count,
        full_odd_spectrum_second_eigenvalue_lower=400,
        certified_uniform_error_upper='1e-77',
        polynomial_endpoint=bracket(u1),
        alpha_polynomial=bracket(alpha_polynomial),
        alpha_exact_pswf=bracket(alpha_true),
        B=bracket(B), C=bracket(C), S=bracket(S), T=bracket(T),
        negative_torus_laguerre=bracket(torus),
        coarse_torus_enclosure=['-1.886','-1.884'],
        critical_strip_zero_certificate=critical_strip_certificate,
        ldl_pivot_signs=['-' if p < 0 else '+' for p in pivots],
        seconds=time.monotonic()-started)
    target = OUT / f'torus_certificate_p{dps}.json'
    target.write_text(json.dumps(result, indent=2))
    print(json.dumps({k:result[k] for k in [
        'status','interval_decimal_precision','certified_residual_norm_upper',
        'negative_pivots','full_odd_spectrum_second_eigenvalue_lower',
        'certified_uniform_error_upper','coarse_torus_enclosure','seconds'
    ]}, indent=2), flush=True)
    print('saved', target.name, flush=True)
    print('Limiting imaginary root:', root_lower, '< y_star <', root_upper,
          '; derivative > 2; critical-strip certificate PASS', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--dps', type=int, default=400)
    certify(parser.parse_args().dps)
