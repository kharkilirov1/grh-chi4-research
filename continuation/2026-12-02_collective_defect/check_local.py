"""Exact witnesses for the finite adjoint box inverse. --arb adds genuine log atoms.

The tested profiles are polynomial/spline, not the original Gevrey kernel.
"""
import argparse
from fractions import Fraction as F
from math import comb, factorial as fact


def coeffs(m):
    b = [F(1)]
    for k in range(1, m):
        b.append(-sum(b[j] * F((-1)**(k-j), fact(k-j+1)) for j in range(k)))
    return b


def mu(a):
    sign, p = 1, 2
    while p*p <= a:
        if a % p == 0:
            a //= p
            if a % p == 0:
                return 0
            sign = -sign
        p += 1
    return -sign if a > 1 else sign


def M(a):
    return mu(a)*(0, 1, 0, -1)[a % 4]


def reference_mu(n):
    # Independent divisor recurrence mu * 1 = delta(1).
    a = [0, 1]
    for k in range(2, n+1):
        a.append(-sum(a[j] for j in range(1, k) if k % j == 0))
    return a


def algebra():
    b = coeffs(22)
    # Independent exact average of monomials, not another formal series.
    v = F(3, 17)
    for k in range(20):
        for x in [F(-2, 7), F(4, 9), F(17, 3)]:
            def integ(y, wrong=False):
                return sum(b[j]*(-v if wrong else v)**j * F(fact(k),fact(k-j))
                           * y**(k+1-j)/(k+1-j) for j in range(k+1))
            assert (integ(x)-integ(x-v))/v == x**k
            if k == 1:
                assert (integ(x, True)-integ(x-v, True))/v == x-v
    central = [sum(b[j]*F((-1)**(k-j),2**(k-j)*fact(k-j)) for j in range(k+1))
               for k in range(18)]
    assert all(central[j] == 0 for j in range(1,18,2))
    assert central[:5] == [1, 0, F(-1,24), 0, F(7,5760)]
    print("exact: 60 monomial identities; reversed orientation shifts x to x-v;"
          " centered q2=-1/24, q4=7/5760")


def edges():
    # Degree-5 cardinal spline compact on [0,6], four continuous derivatives.
    # True M(a); rational x_a=(a-105)/4 proxies, rational 1/a weights (not 1/sqrt a).
    k, m, v = 5, 4, F(2,3)
    b = coeffs(m)
    def G(x, j):
        # j=-1 denotes primitive.
        return sum((-1)**i*comb(k+1,i)*max(0,x-i)**(k-j)*F(fact(k),fact(k-j))
                   for i in range(k+2))
    def P(x):
        return sum(b[j]*v**j*G(x,j-1) for j in range(m))
    atoms = [(F(a-105,4),F(M(a),a)) for a in range(99,141) if M(a)]
    points = sorted({F(0),F(6)}|{z for x,_ in atoms for z in (x-v,x) if 0<z<6})
    raw = sum(w*G(x,0) for x,w in atoms)
    data_integral = F(0)
    for l,r in zip(points,points[1:]):
        mid = (l+r)/2
        data_integral += sum(w/v for x,w in atoms if mid < x <= mid+v)*(P(r)-P(l))
    residual = sum(w*(G(x,0)-(P(x)-P(x-v))/v) for x,w in atoms)
    assert raw == data_integral+residual and residual != 0
    assert any(6<x<6+v for x,_ in atoms) and all(G(F(-1,4),j)==0 for j in range(m))
    # A subtle error: VQ-g can reach U+v, even though Q is supported in W.
    lost = sum(w*(G(x,0)-(P(x)-P(x-v))/v) for x,w in atoms if x>6)
    assert lost != 0
    print(f"exact: finite spline split at both ends; unpaid right-edge term={lost}; "
          f"complete residual={residual}")


def arb_atoms():
    from flint import arb, ctx
    ctx.prec = 190
    ref = reference_mu(140)
    assert all(mu(n)==ref[n] for n in range(1,141))
    b = coeffs(7)
    aF = lambda x: arb(x.numerator)/x.denominator
    v = arb(1)/8
    atoms = [(arb(a).log(), M(a)/arb(a).sqrt()) for a in range(81,138) if M(a)]
    assert all(4<x-v<x<5 for x,_ in atoms)
    pts = sorted([z for x,_ in atoms for z in (x,x-v)], key=float)
    assert all(l<r for l,r in zip(pts,pts[1:]))
    def primitive(y, wrong):
        # Integral of Q_7 (x-9/2)^6.
        u=y-arb(9)/2
        return sum(aF(b[j]*F(fact(6),fact(6-j)*(7-j)))*
                   (-v if wrong else v)**j*u**(7-j) for j in range(7))
    def step_integral(wrong):
        total=arb(0)
        for l,r in zip(pts,pts[1:]):
            mid = (l+r)/2
            assert all(mid<x-v or mid>x or x-v<mid<x for x,_ in atoms)
            total += sum((w/v for x,w in atoms if x-v<mid<x), arb(0))*(
                primitive(r,wrong)-primitive(l,wrong))
        return total
    raw = sum((w*(x-arb(9)/2)**6 for x,w in atoms),arb(0))
    resid, wrong = raw-step_integral(False), raw-step_integral(True)
    assert resid.contains(0) and abs(resid)<arb(10)**-40
    assert not wrong.contains(0)
    const=(1+arb(-3).exp())**4/25
    assert const<arb(49)/1000
    print(f"Arb: {len(atoms)} actual signed atoms log(a), M(a)/sqrt(a); "
          f"direct minus integrated={resid.str(5)}; reversed={wrong.str(8)}; "
          f"energy constant <= {const.str(12)}")


def sign2(a,b):
    """Sign of a+b*sqrt(2), no floating comparisons."""
    if a == 0: return (b>0)-(b<0)
    if b == 0 or (a>0)==(b>0): return (a>0)-(a<0)
    if a*a > 2*b*b: return (a>0)-(a<0)
    return (b>0)-(b<0)


def pell_walk():
    q,p=1,0
    for lev in range(1,6):
        q,p=3*q+4*p,2*q+3*p
        assert q*q-2*p*p==1
        i,k=0,0
        # Positions (a-101)/2, true M(a) and rational amplitudes M(a)/a.
        # Start at x=-h/2 so that the tiny final interval always contains atom 101.
        def count(i,k):
            return sum((F(M(a),a) for a in range(95,109)
                        if sign2(101-a+2*i-q,2*k+p)>=0), F(0))
        begin=count(i,k)
        pos,neg=F(0),F(0)
        for _ in range(q+p):
            down=sign2(i,k-1)>=0
            ii,kk=(i,k-1) if down else (i+1,k)
            assert ii<=q and -kk<=p
            assert sign2(ii,kk)>=0 and sign2(1-ii,1-kk)>=0
            inc=count(ii,kk)-count(i,k)
            if down: neg+=inc
            else: pos+=inc
            i,k=ii,kk
        assert (i,k)==(q,-p) and M(101)==-1
        assert pos+neg==count(q,-p)-begin==F(-1,101)
        assert pos!=pos+neg
    print(f"exact: 5 bounded Pell walks in Z[sqrt(2)]; last {q}+{p} steps,"
          f" signed={pos+neg}, ignoring down steps={pos}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--arb", action="store_true")
    opts = cli.parse_args()
    algebra()
    edges()
    pell_walk()
    if opts.arb:
        arb_atoms()
