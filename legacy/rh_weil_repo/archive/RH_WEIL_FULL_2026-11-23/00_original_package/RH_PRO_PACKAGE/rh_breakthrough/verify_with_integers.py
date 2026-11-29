"""Independent certificate verifier using only Python's standard library.

All interval endpoints are integers on the grid 10^-400. Every operation
rounds outwards by integer floor/ceiling. Pi uses Machin's alternating
series; logarithms use the positive atanh series with an explicit tail;
hyperbolic functions use Taylor series with a geometric tail bound.
There is no floating-point arithmetic in any verification assertion,
and no mpmath, numerical eigensolver, or external special-function call.

This checks the numerical hypotheses in PROOF_c48.md. The Kronecker,
spectral, and Hurwitz arguments are mathematical proofs in that file.
"""
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
from math import isqrt
import hashlib
import json
import time

DIGITS = 400
SCALE = 10**DIGITS
TAIL = 10**(DIGITS-350)


def ceildiv(a,b):
    return -((-a)//b)


class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, other):
        v = iv(other)
        return I(self.lo+v.lo, self.hi+v.hi)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self, other):
        return self+-iv(other)

    def __rsub__(self, other):
        return iv(other)+-self

    def __mul__(self, other):
        v = iv(other)
        p = [a*b for a in (self.lo,self.hi) for b in (v.lo,v.hi)]
        return I(min(p)//SCALE,ceildiv(max(p),SCALE))
    __rmul__ = __mul__

    def __truediv__(self, other):
        v = iv(other)
        assert v.lo > 0 or v.hi < 0, 'Division interval contains zero'
        if v.hi < 0:
            return (-self)/(-v)
        return I(min(a*SCALE//b for a in (self.lo,self.hi) for b in (v.lo,v.hi)),
                 max(ceildiv(a*SCALE,b) for a in (self.lo,self.hi) for b in (v.lo,v.hi)))

    def __rtruediv__(self, other):
        return iv(other)/self

    def __pow__(self, exponent):
        assert isinstance(exponent,int) and exponent >= 0
        ans, base = iv(1), self
        while exponent:
            if exponent % 2:
                ans *= base
            base = base.square()
            exponent //= 2
        return ans

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2,self.hi**2)
        return I(low//SCALE,ceildiv(max(self.lo**2,self.hi**2),SCALE))

    def sqrt(self):
        assert self.lo >= 0
        low = isqrt(self.lo*SCALE)
        high = isqrt(self.hi*SCALE)
        if high*high != self.hi*SCALE:
            high += 1
        return I(low,high)

    def __lt__(self, other):
        return self.hi < iv(other).lo

    def __gt__(self, other):
        return self.lo > iv(other).hi

    def bounds(self):
        def decimal(n):
            sign = '-' if n < 0 else ''
            a,b = divmod(abs(n),SCALE)
            return sign+str(a)+'.'+str(b).zfill(DIGITS)
        return [decimal(self.lo),decimal(self.hi)]


def iv(x):
    if isinstance(x,I):
        return x
    assert not isinstance(x,float)
    v = Fraction(x)
    return I(v.numerator*SCALE//v.denominator,
             ceildiv(v.numerator*SCALE,v.denominator))


def atan_inverse(q):
    total = iv(0)
    power, k = q, 0
    while True:
        term = iv(Fraction(1,(2*k+1)*power))
        total += term if k % 2 == 0 else -term
        power *= q*q
        k += 1
        next_upper = ceildiv(SCALE,(2*k+1)*power)
        if next_upper <= 1:
            # Alternating-series remainder has the sign of the next term.
            return total + (I(0,next_upper) if k % 2 == 0 else I(-next_upper,0))


def log_reduced(m):
    assert Fraction(1) <= m <= Fraction(2)
    y = iv((m-1)/(m+1))
    y2 = y.square()
    total, power, k = iv(0), y, 0
    while True:
        total += 2*power/(2*k+1)
        k += 1
        power *= y2
        remainder = 2*power/((2*k+1)*(1-y2))
        if remainder.hi < TAIL:
            return total+I(0,remainder.hi)


LOG2 = log_reduced(Fraction(2))


@lru_cache(None)
def log_integer(n):
    assert isinstance(n,int) and n >= 1
    k = n.bit_length()-1
    return k*LOG2+log_reduced(Fraction(n,2**k))


def hyperbolic(x, odd=False):
    x = iv(x)
    x2 = x.square()
    assert x2 < 4
    term, total, k = iv(1), iv(1), 0
    while True:
        den = (2*k+2)*(2*k+3) if odd else (2*k+1)*(2*k+2)
        term = term*x2/den
        k += 1
        # From this term onwards the ratio is at most 1/2 (k>=1,
        # x^2<4). Bound all not-yet-added terms by twice this term.
        if term.hi < TAIL:
            enclosed = total+I(0,2*term.hi)
            return x*enclosed if odd else enclosed
        total += term


def polynomial_product_integral(coeff):
    # Polynomial convolution first, then integrate coefficients exactly
    # up to outward interval arithmetic. This differs from the other
    # verifier's double sum of pairwise integrals.
    out = [iv(0)]*(2*len(coeff)-1)
    for i in range(1,len(coeff),2):
        for j in range(1,len(coeff),2):
            out[i+j] += coeff[i]*coeff[j]
    return sum((2*out[k]/(k+1) for k in range(0,len(out),2)),iv(0))


def evaluate(coeff,x):
    ans = iv(0)
    for v in reversed(coeff):
        ans = ans*x+v
    return ans


def liouville(n):
    sign = 1
    for d in range(3,n+1,2):
        while n%d == 0:
            n //= d
            sign = -sign
    assert n == 1
    return sign


def main():
    start = time.monotonic()
    root = Path(__file__).resolve().parent
    source = root/'torus_obstruction_c48_K105.json'
    raw = json.loads(source.read_text())
    assert (raw['c'],raw['q'],raw['K']) == (48,4,105)
    f = [Fraction(v) for v in raw['coeff']]
    assert len(f) == 210 and all(f[k] == 0 for k in range(0,210,2))
    p = list(map(iv,f))
    pi = 16*atan_inverse(5)-4*atan_inverse(239)
    b2 = 576*pi.square()
    e = iv(2-6*f[3]/f[1])
    assert 224 < e and e < 225
    norm2 = polynomial_product_integral(p)
    assert norm2 > '0.999' and norm2 < '1.001'
    r = [iv(0)]*(len(p)+2)
    for j,v in enumerate(p):
        r[j] += (j*(j+1)-e)*v
        if j >= 2:
            r[j-2] -= j*(j-1)*v
        r[j+2] += b2*v
    residual2 = polynomial_product_integral(r)/norm2
    assert residual2 < '1e-160'

    # Squared Legendre coefficients avoid square roots in the inertia
    # calculation entirely.
    link2 = lambda l: Fraction((l+1)**2,(2*l+1)*(2*l+3))
    beta2 = b2.square()*link2(209)*link2(210)
    tau = beta2/(211*212-400)
    assert tau < 50
    pivot, negatives, signs = None,0,[]
    for k in range(105):
        l = 2*k+1
        current = l*(l+1)+b2*(link2(l)+link2(l-1))-450
        if k:
            current -= b2.square()*link2(l-2)*link2(l-1)/pivot
        assert current < 0 or current > 0
        if current < 0:
            negatives += 1
        signs.append('-' if current < 0 else '+')
        pivot = current
    assert negatives == 1
    rb = iv('1e-80')
    assert e+rb < 400
    eta_estimate = (1+e+b2)*iv(2).sqrt()*rb/(400-e)+2*rb
    assert eta_estimate < '1e-77'
    u = [v/norm2.sqrt() for v in p]
    endpoint = evaluate(u,iv(1))
    chi = lambda n: 1 if n%4 == 1 else -1 if n%4 == 3 else 0
    numerator = sum((chi(n)*evaluate(u,iv(Fraction(n,48)))
                     for n in range(1,49,2)),iv(0))
    err = iv('1e-77')
    eta = I(-err.hi,err.hi)
    assert endpoint+eta > 0
    alpha = (numerator+24*eta)/(iv(48).sqrt()*(endpoint+eta))
    assert alpha > '1.029' and alpha < '1.031'
    # A broad obstruction needs only elementary rational bounds:
    # alpha in [1,7/5], B=sum sigma(n)/sqrt(n)<-7/5, and
    # A=sum sigma(n)/n>1/8 imply G(0)<0<G(i/2).
    # sqrt(48)>27/4 then gives sqrt(48)*(1+A)-7>19/32.
    A_exact = sum((Fraction(liouville(n),n) for n in range(1,49,2)),Fraction(0))
    B_upper = Fraction(0)
    for n in range(1,49,2):
        k = isqrt(n*1000**2)
        B_upper += Fraction(1000,k) if liouville(n)>0 else -Fraction(1000,k+1)
    assert A_exact > Fraction(1,8) and B_upper < -Fraction(7,5)
    assert alpha > 1 and alpha < Fraction(7,5)
    a = log_integer(48)/2

    def g(y, derivative=False):
        if derivative:
            return alpha*a*hyperbolic(a*y,True)+sum((
                liouville(n)*(a-log_integer(n))*hyperbolic((a-log_integer(n))*y,True)/iv(n).sqrt()
                for n in range(1,49,2)),iv(0))
        return alpha*hyperbolic(a*y)+sum((
            liouville(n)*hyperbolic((a-log_integer(n))*y)/iv(n).sqrt()
            for n in range(1,49,2)),iv(0))

    left, right = g(iv('0.4204')),g(iv('0.4205'))
    derivative = g(I(iv('0.4204').lo,iv('0.4205').hi),True)
    assert left < 0 and right > 0 and derivative > 2
    result = dict(status='PASS',verifier='standard-library integer intervals',
                  interval_grid_decimal_digits=DIGITS,
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  pi=pi.bounds(), norm_squared=norm2.bounds(),
                  residual_norm_squared=residual2.bounds(),
                  residual_norm_upper='1e-80', schur_correction=tau.bounds(),
                  negative_pivots=negatives,pivot_signs=signs,
                  second_odd_eigenvalue_lower=400,
                  uniform_error_upper='1e-77',alpha=alpha.bounds(),
                  general_alpha_interval=['1','7/5'],
                  general_obstruction_A_exact=str(A_exact),
                  general_obstruction_B_rational_upper=str(B_upper),
                  imaginary_root_enclosure=['0.4204','0.4205'],
                  g_at_lower=left.bounds(),g_at_upper=right.bounds(),
                  derivative=derivative.bounds(),
                  seconds=time.monotonic()-start)
    path = root/'torus_certificate_integers.json'
    path.write_text(json.dumps(result,indent=2))
    print(json.dumps({k:result[k] for k in ['status','verifier','residual_norm_upper',
          'negative_pivots','second_odd_eigenvalue_lower','uniform_error_upper',
          'imaginary_root_enclosure','seconds']},indent=2),flush=True)


if __name__ == '__main__':
    main()
