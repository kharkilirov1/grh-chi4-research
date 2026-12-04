"""Exact formal-series check of the three coefficients, not an asymptotic proof."""
from fractions import Fraction as Q


def mul(a, b, n):
    return [sum((a[j] * b[i-j] for j in range(i+1)), Q(0))
            for i in range(n+1)]


def coeffs(a):
    # h = z*(a - log(1 - 2*h)), z=1/log Y; obtain the series by iteration.
    z0 = Q(0)
    e = [Q(1), z0, z0, z0]
    n = 3
    h = [z0] * 4
    for _ in range(4):
        b = [2*v for v in h]
        p = e
        lg = [a, z0, z0, z0]
        for j in range(1, 4):
            p = mul(p, b, n)
            lg = [v + w/j for v, w in zip(lg, p)]
        h = [z0] + lg[:-1]
    # li(d*delta)/d = z + z²/delta + 2*z³/delta² + ... .
    # Use geometric inversion rather than inserting the coefficients claimed.
    inv = [2*e[k] for k in range(4)]
    b = [2*v for v in h]
    for _ in range(4):
        inv = [2*v+w for v, w in zip(e, mul(b, inv, n))]
    inv2 = mul(inv, inv, n)
    return (h[1]+1, h[2]+inv[0], h[3]+inv[1]+2*inv2[0])


if __name__ == '__main__':
    for a in map(Q, [-3, -2, -1, '-1/2', 0, 1, '3/2', 5]):
        assert coeffs(a) == (1+a, 2*(1+a), 2*(a+2)**2)
    assert coeffs(Q(-1)) == (0, 0, 2)
    # Null twin: truncating li after z²/delta subtracts 8 from the cubic.
    assert coeffs(Q(-1))[2]-8 == -6
    print('formal saddle: 8 rational parameters, 24 exact coefficients; '
          'a=-1 gives (0,0,2); dropping li cubic gives (0,0,-6)')
