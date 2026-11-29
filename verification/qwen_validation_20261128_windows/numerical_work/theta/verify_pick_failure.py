#!/usr/bin/env python3
"""Rigorous interval evaluation of the forced beta-theta Mellin symbol.

Taylor subtraction, a proved Cauchy bound, and composite Gauss-Legendre 8
with explicit analytic remainder.  No zeros of beta and no GRH are used.
"""
from fractions import Fraction
from math import factorial
from pathlib import Path
import json
import mpmath as mp
from mpmath import iv

mp.mp.dps = 100
iv.dps = 80
I = iv.mpf
one = I(1)
R = I('0.7')
rho = I('0.5')
eps = I('0.01')
d = iv.pi/4*iv.exp(-2*R)*iv.cos(2*R)
B = iv.exp(3*R/2)*(1/d+iv.sqrt(iv.pi/d))

# Exact rational derivative polynomials of exp(3u/2-a exp(2u)).
polys = [[Fraction(1)]]
for j in range(24):
    old = polys[-1]
    new = [Fraction(0)]*(len(old)+1)
    for k,c in enumerate(old):
        new[k] += (Fraction(3,2)+2*k)*c
        new[k+1] -= 2*c
    polys.append(new)

def polyval(c,x):
    y=I(0)
    for v in reversed(c):
        y=y*x+I(v.numerator)/v.denominator
    return y

N=61
qt=I(N+2)/N*iv.exp(-4*d*(N+1))
ctail=2*iv.exp(3*R/2)*N*iv.exp(-d*N*N)/(1-qt)
coeffs=[]
for j in range(0,25,2):
    z=I(0)
    for n in range(1,N,2):
        a=iv.pi*n*n/4
        z+=2*n*(-1)**((n-1)//2)*iv.exp(-a)*polyval(polys[j],a)/factorial(j)
    coeffs.append(z+I([-1,1])*ctail/R**j)

def P8(x):
    return (6435*x**8-12012*x**6+6930*x**4-1260*x*x+35)/128
def P8prime(x):
    return (51480*x**7-72072*x**5+27720*x**3-2520*x)/128

# Bracket all eight roots of the exact degree-eight Legendre polynomial.
nodes=[]
previous_upper=I(0)
for seed in ['.18','.53','.80','.96']:
    root=mp.findroot(P8,mp.mpf(seed))
    scale=mp.mpf(10)**70
    lower=mp.floor(root*scale)/scale
    upper=lower+1/scale
    lo,hi=I(mp.nstr(lower,100)),I(mp.nstr(upper,100))
    assert previous_upper<lo and hi<1
    previous_upper=hi
    assert P8(lo)*P8(hi)<0
    t=I([mp.nstr(lower,100),mp.nstr(upper,100)])
    assert P8prime(t)**2>0
    w=2/((1-t*t)*P8prime(t)**2)
    nodes.extend([(-t,w),(t,w)])

def kernel(u):
    x=iv.exp(2*u)
    finite=sum((2*n*(-1)**((n-1)//2)*iv.exp(3*u/2-iv.pi*n*n*x/4)
                for n in range(1,15,2)),I(0))
    n=15
    q=I(n+2)/n*iv.exp(-iv.pi*iv.exp(2*u.a)*(n+1))
    tail=2*iv.exp(3*u.b/2)*n*iv.exp(-iv.pi*n*n*iv.exp(2*u.a)/4)/(1-q)
    return finite+I([-1,1])*tail

def poly_even(u):
    v=u*u
    val=I(0)
    for c in reversed(coeffs):
        val=val*v+c
    return val

panels=[]
a=eps
while a<rho:
    b=a*I(41)/40
    if b>rho:
        b=rho
    panels.append((a,b,True))
    a=b
for j in range(100):
    a=rho+I(j)/40
    panels.append((a,a+I(1)/40,False))

# Cache real-node evaluations; the same nodes serve both Mellin integrals.
evaluated=[]
for a,b,near in panels:
    mid=(a+b)/2
    half=(b-a)/2
    points=[]
    for t,w in nodes:
        u=mid+half*t
        val=kernel(u)
        if near:
            val-=poly_even(u)
        points.append((u,half*w*val))
    evaluated.append((a,b,near,points))

CGL=I(factorial(8)**4)/(17*factorial(16)**2)

def mellin(p):
    sigma=p.real
    tau=abs(p.imag)
    result=iv.mpc(0)
    error=I(0)
    for j,c in enumerate(coeffs):
        a=2*p+2*j+1
        result+=c*iv.exp(a*iv.ln(rho))/a

    for a,b,near,points in evaluated:
        result+=sum((iv.exp(2*p*iv.ln(u))*v for u,v in points),iv.mpc(0))
        mid=(a+b)/2
        rad=mid/4 if near else I('.2')
        zlo=mid.a-rad.b
        zhi=mid.b+rad.b
        angle=rad.b/zlo  # >= max |arg(z)| on the disk
        power=zlo**(2*sigma)*iv.exp(2*tau*angle)
        if near:
            kernel_bound=B*(zhi/R)**26/(1-(zhi/R)**2)
        else:
            X=iv.exp(2*(mid.a-rad.b))*iv.cos(2*rad.b)
            q=3*iv.exp(-2*iv.pi*X)
            assert q<1
            kernel_bound=2*iv.exp(3*(mid.b+rad.b)/2-iv.pi*X/4)/(1-q)
        # The 16th derivative in the quadrature remainder is evaluated at
        # an arbitrary point of the panel.  Its Cauchy disk must fit inside
        # the disk centered at mid on which kernel_bound was proved.
        derivative_radius=rad-(b-a)/2
        assert derivative_radius>0
        error+=CGL*(b-a)**17/derivative_radius**16*power*kernel_bound

    # The near-origin remainder is O(u^26), uniformly by the same disk bound.
    q=2*sigma+27
    assert q>0
    low_tail=B/R**26/(1-(eps/R)**2)*eps**q/q
    # For u>=3, u^(2sigma)<=3^(2sigma); integrate after x=exp(2u).
    high_tail=3**(2*sigma)*(4/iv.pi)*iv.exp(-I('1.5')-iv.pi*iv.exp(6)/4)
    total_error=error+low_tail+high_tail
    result+=iv.mpc(I([-1,1])*total_error,I([-1,1])*total_error)
    return result,{'quadrature':str(error),'near_tail':str(low_tail),
                   'far_tail':str(high_tail),'total':str(total_error)}

z=iv.mpc(I('-5.25'),I('.5'))
den,den_errors=mellin(z)
num,num_errors=mellin(z-1)
phi=(4*z-2)*num/den
A=phi.real
C=phi.imag
constant=(z.real**2+z.imag**2)*C
slope=z.real*C+z.imag*A
endpoint=constant+I('1.5')*slope

checks={
    'denominator_away_from_zero':bool(abs(den)>1),
    'phi_real_above_40':bool(A>40),
    'phi_im_below_minus_4':bool(C<-4),
    'bessel_index_slope_positive':bool(slope>0),
    'bessel_index_endpoint_below_minus_49':bool(endpoint<-49),
    'sqrt_kernel_second_derivative_negative':bool(2*coeffs[2]<I('-.08')),
}
assert all(checks.values()),checks
payload={
    'status':'verified_elementary_interval_bounds',
    'scope':'Failure of the forced Mellin symbol to be Pick; not a counterexample to GRH',
    'mpmath_version':mp.__version__,'interval_dps':iv.dps,
    'point':{'real':'-21/4','imag':'1/2'},
    'method':{'theta_taylor_terms':13,'theta_terms_for_coefficients':30,
              'theta_terms_at_quadrature_nodes':7,'near_cutoff':'.01',
              'subtraction_endpoint':'.5','upper_cutoff':3,
              'quadrature':'composite Gauss-Legendre 8, isolated exact nodes and Cauchy remainder',
              'panel_count':len(panels),'global_cauchy_radius':'.7'},
    'checks':checks,
    'values':{'M_z':str(den),'M_z_minus_one':str(num),'phi':str(phi),
              'index_numerator_slope':str(slope),
              'index_numerator_at_3_over_2':str(endpoint),
              'sqrt_kernel_second_derivative':str(2*coeffs[2])},
    'denominator_errors':den_errors,'numerator_errors':num_errors,
}
path=Path(__file__).with_name('pick_failure_intervals.json')
path.write_text(json.dumps(payload,indent=2)+'\n')
print(json.dumps(payload,indent=2))
