"""Interval certificate for two critical-line zeros of Dirichlet beta,
their Jordan residues, and combinations in the 19 by 9 Toeplitz test.
Python 3 and mpmath. All certification comparisons use interval endpoints.
"""
from math import comb
from mpmath import iv

iv.dps = 40
pi = iv.pi
H1, H2 = 18, 8
K = 550
one = iv.mpf(1)
half = one / 2
g1 = iv.mpf(['6.02094890469759660', '6.02094890469759670'])
g2 = iv.mpf(['10.24377030416655450', '10.24377030416655460'])
integers = [2*j+1 for j in range(K)]
logs = [iv.log(iv.mpf(x)) for x in integers]

# Exact rational Euler weights. Numerators are tail sums of row K of Pascal's triangle.
cum = 0
weights = []
for j in range(K):
    cum += comb(K, j)
    weights.append(((-1)**j)*(one*(2**K-cum))/(2**K))
coeff = {sig:[w*(iv.mpf(n)**(-sig)) for w,n in zip(weights,integers)]
         for sig in (0.5, 2.5)}

def beta_value(sig, t, derivative=False):
    x = iv.mpf(sig)
    terms = [w*iv.exp(iv.mpc(0, -t*ln)) for w,ln in zip(coeff[sig], logs)]
    if derivative:
        terms = [-term*ln for term,ln in zip(terms,logs)]
    approx = iv.mpc(0)
    for term in terms:
        approx += term
    # At Re(s)=1/2 the inverse gamma modulus is exact; use recurrence at 5/2.
    inv_gamma = iv.sqrt(((iv.exp(pi*t)+iv.exp(-pi*t))/2)/pi)
    if sig == 2.5:
        inv_gamma /= abs(iv.mpc(half,t))*abs(iv.mpc(1+half,t))
    err = iv.gamma(x)*inv_gamma/(2**K)
    if derivative:
        # |psi(s)| <= 1+4|s-1| at Re(s)>=1/2, by its convergent series.
        err = (1+4*abs(iv.mpc(x-1,t)))*err + inv_gamma/(2**K)*(1/x**2+iv.gamma(x+1))
    r = iv.mpf([-1,1])*err
    return approx+iv.mpc(r,r)

def completed_real(t):
    s=iv.mpc(half,t)
    return ((4/pi)**((s+1)/2)*iv.gamma((s+1)/2)*beta_value(0.5,t)).real

def certify_zero_and_residue(t, lo, hi):
    left, right = completed_real(t.a), completed_real(t.b)
    assert (left>0 and right<0) or (left<0 and right>0)
    s=iv.mpc(half,t)
    deriv=abs(beta_value(0.5,t,True))
    assert deriv>0
    # Simplified via beta functional equation and Gamma(z+1)=z Gamma(z).
    res=(iv.mpf(2)**(-one/4))*(4/pi)**2*abs(s-1)/2
    res *= abs(iv.gamma((4-s)/2))*abs(beta_value(2.5,-t))/deriv
    assert res>iv.mpf(lo) and res<iv.mpf(hi)
    print('simple critical zero, residue in',lo,hi, flush=True)
    return res

def run():
    r1 = certify_zero_and_residue(g1, '0.26177829718','0.26177829722')
    r2 = certify_zero_and_residue(g2, '0.02324406902','0.02324406905')
    # gamma_j can be anywhere in its enclosed interval. Distinctness and values
    # for the opposite frequencies follow by real conjugation.
    verified=0
    lower=iv.mpf(1)
    for a in range(H1+1):
        for b in range(-H2,H2+1):
            if (a==0 and b<=0) or (a,b) in ((1,0),(0,1)):
                continue
            t=a*g1+b*g2
            assert abs(t)>iv.mpf('0.001')
            v=abs(beta_value(0.5,t))
            assert v>iv.mpf('0.00001')
            if float(v.a)<float(lower.a):
                lower=v.a
            verified+=1
    value=2*r1*iv.cos(pi/(H1+2))+2*r2*iv.cos(pi/(H2+2))
    assert value>iv.mpf('0.5613235905')
    print('regular positive/negative frequency pairs:',verified)
    print('smallest computed lower endpoint:',lower)
    print('lower bound from two zeros:',value)

if __name__ == '__main__':
    run()
