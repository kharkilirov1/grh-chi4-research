"""Interval certificate for chi_4's first theta-kernel deflation.
Requires mpmath. Verifies the curvature >= 8.8 on [0, 1.5]
for every gamma in the stated bracket, and brackets a real Fourier zero.
For |t| >= 1.5 use the analytic tail estimate in the accompanying derivation.
The unnormalised density is used; log curvature is invariant under scaling.
"""
from mpmath import iv

iv.dps = 35
I = iv.mpf
LOW, HIGH = '6.02094888', '6.02094893'
a = iv.pi / 4
r = I('0.02')
h = I(1) / 4000
T = I('2.2')
M, CORE = 8800, 6000
ZERO = I(0)

def interval(lo, hi):
    return I([lo, hi])

def sym(E):
    return interval(-E.b, E.b)

def nonnegative(E):
    return interval(ZERO, E.b)

def certify(gamma, check_core=True):
    def values(k):
        t = I(k) / 8000  # Simpson midpoint grid
        lam = a * iv.exp(2*t)
        pref = iv.exp(I('1.5') * t)
        # Alternating series, four terms: next positive term bounds the tail.
        s = ZERO
        for j in range(4):
            d = 2*j + 1
            s += (-1)**j * d * iv.exp(-d*d*lam)
        p = pref * interval(s.a, (s + 9*iv.exp(-81*lam)).b)
        sn, cs = iv.sin(gamma*t), iv.cos(gamma*t)
        return t, p, sn, cs, p*cs, p*sn, lam

    V = [values(k) for k in range(2*M+1)]
    # Cauchy bound on the fourth derivative of p(t)cos(gamma*t)
    # and p(t)sin(gamma*t), on a complex disk of radius r.
    # On cell [x,x+h], their complex modulus is at most
    # 2 exp(1.5*(x+h+r)+gamma*r-lambda(x)*exp(-2*r)*cos(2*r)).
    qfac = iv.exp(-2*r)*iv.cos(2*r)
    coef = h**5/2880 * 24/r**4 * 2 * iv.exp(I('1.5')*(h+r)+gamma*r)
    lamT = V[-1][-1]
    # Absolute tail integral of the unnormalised theta density beyond T.
    tail = 2*iv.exp(I('1.5')*T-lamT)/(2*lamT-I('1.5'))
    re = im = sym(tail)
    qs = [None]*(CORE+1)
    for i in range(M-1,-1,-1):
        x,p,sn,cs,f,g,lam = V[2*i]
        _,_,_,_,fm,gm,_ = V[2*i+1]
        _,_,_,_,fr,gr,_ = V[2*i+2]
        E = coef*iv.exp(I('1.5')*x-lam*qfac)
        re += h/6*(f+4*fm+fr)+sym(E)
        im += h/6*(g+4*gm+gr)+sym(E)
        if i <= CORE:
            q = gamma*(cs*im-sn*re)
            qp = -gamma**2*(cs*re+sn*im)
            qs[i] = q, qp

    if not check_core:
        return qs[0][1]

    # Enclose q and q' throughout each cell by exact backward Duhamel
    # propagation. The known decreasing theta density bounds the forcing.
    D = interval(ZERO,h.b)
    co, si = iv.cos(gamma*D), iv.sin(gamma*D)
    minK = float('inf')
    for i in range(CORE):
        pleft, pright = V[2*i][1], V[2*i+2][1]
        p = interval(pright.a, pleft.b)
        qR,qpR = qs[i+1]
        q = qR*co-qpR*si/gamma+nonnegative(gamma**2*h**2/2*pleft)
        qp = gamma*qR*si+qpR*co-nonnegative(gamma**2*h*pleft)
        assert q.a > 0, (i, 'positivity', q)
        K = gamma**2*(1-p/q)+(qp/q)**2
        assert K.a >= I('8.8'), (i, 'curvature', K)
        minK = min(minK,float(K.a))  # reporting only, not used in assertions
    print('PASS:',CORE,'cells; curvature >= 8.8 on [0,1.5].')
    print('Smallest interval lower endpoint (display approximation):',minK)
    return qs[0][1]

if __name__ == '__main__':
    certify(I([LOW,HIGH]))
    lo = certify(I(LOW),False)
    hi = certify(I(HIGH),False)
    assert lo.b < 0 and hi.a > 0, (lo,hi)
    print('PASS: q_gamma_prime(0) brackets a zero:',lo,hi)
    print('For a Fourier zero, evenness extends the result to negative t.')
