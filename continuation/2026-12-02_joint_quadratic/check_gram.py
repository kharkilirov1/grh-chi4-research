"""Finite rational controls for the horizontal Gram theorem, NOT a proof of its asymptotics."""

from fractions import Fraction as Q
from sympy import I, Matrix, Rational, conjugate, expand_complex, simplify


def arithmetic():
    # A finite output model. Replace n^(-1/2) by 1/n in both routes.
    # Distinct nonzero full outputs chosen so neither can fake the annihilation.
    def mu(n):
        if n == 1:
            return 1
        return -sum(mu(j) for j in range(1, n) if n % j == 0)

    def chi(n):
        return (0, 1, 0, -1)[n % 4]

    columns = [[] for _ in range(5)]
    target = []
    for n in (15, 45):
        given = sum((Q(mu(a) * chi(a) * chi(n//a), n)
                     for a in range(8, n + 1) if n % a == 0), Q())
        cs = [Q() for _ in range(5)]
        labels = (1, 3, 9, 27)
        for a in range(1, 8):
            if n % a:
                continue
            q = n // a
            idx = labels.index(q) if q in labels else 4
            cs[idx] -= Q(mu(a) * chi(a) * chi(q), n)
        assert sum(cs) == given != 0
        for c, v in zip(columns, cs):
            c.append(v)
        target.append(given)
    assert target == [Q(-1, 15), Q(1, 45)]
    psi = [1, 3]
    norm = sum(p*p for p in psi)
    amps = [sum(x*p for x, p in zip(c, psi)) for c in columns]
    diag = sum(x*x / norm for x in amps)
    cross = sum(x*y/norm for i,x in enumerate(amps)
                for j,y in enumerate(amps) if i != j)
    assert sum(amps) == 0 and diag == -cross == Q(1, 1125)
    wrong = (sum(amps) - 2*amps[1])**2/norm
    assert wrong == Q(2, 1125)
    print("arithmetic: full=(-1/15,1/45); diagonal=1/1125, cross=-1/1125,"
          " combined=0, sign flip on q=3 yields 2/1125")


def window():
    # Smoothed lower-complement toy: w(e^-v)=1+v on [-1,0], then 1.
    # Kernel atoms at both the support endpoint and an interior location.
    atoms = [(-1, Q(1, 3)), (2, Q(2, 3))]
    for l in (0, 1, 2, 3):  # models log q, includes q=1
        val = Q()
        for u, weight in atoms:
            hi = u + 1 + l
            assert hi >= 0
            # Exact piecewise trapezoid, not a large-q approximation.
            bins = [(-1, 0, 0, 1), (0, hi, 1, 1)]
            val += weight * sum(Q((b-a)*(left+right), 2) for a,b,left,right in bins)
        assert val == l + Q(3, 2) + sum(x*m for x,m in atoms)
        if l == 0:
            assert hi == 3 and val == Q(5, 2)
        assert val != l + 1 + sum(x*m for x,m in atoms)
    print("window: four exact masses including endpoint q=1; missing ramp gives error 1/2")


def algebra():
    # Gaussian rational nodes; modulus strictly less than 1 for the second pair.
    z = (3+4*I)/5
    zc = conjugate(z)
    t = (1+I)/3
    nodes = (z, zc, t*z, t*zc)
    v = Matrix([[n**k for n in nodes] for k in range(4)])
    det = simplify(v.det())
    diff = 1
    for j in range(4):
        for i in range(j):
            diff *= nodes[j]-nodes[i]
    assert det != 0 and simplify(det-diff) == 0
    assert simplify(v.extract(range(4), [0,1,0,1]).det()) == 0
    # Confluent at s*=0; (T-zbar)^2(T-z) recovers the linear coefficient.
    a, b = 2+I, -3+5*I
    y = [expand_complex(z**k*(a*k+b)).as_real_imag()[1] for k in range(4)]
    tmp = y
    for w in (z, zc, zc):
        tmp = [simplify(tmp[k+1]-w*tmp[k]) for k in range(len(tmp)-1)]
    assert simplify(tmp[0]-a*z*(z-zc)**2/(2*I)) == 0 and tmp[0] != 0
    # Losing phase information at z=1 really can erase all four imaginary parts.
    assert all((Rational(2)*k+1).as_real_imag()[1] == 0 for k in range(4))
    print("algebra: four distinct nodes rank 4; collided nodes singular;"
          " order-four moment separates, real phase can erase all responses")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    arithmetic()
    window()
    algebra()
