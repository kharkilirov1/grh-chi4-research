"""Finite certificate for three critical frequencies of Dirichlet beta.

Requires Python 3, mpmath and numpy. No tables of zeros or residues are
assumed. The smallest beta values are checked again with full interval
arithmetic. Only integers are used in the vectorized screening step.
"""
from math import comb, isqrt
import numpy as np
from mpmath import iv

iv.dps = 38
Q, Z = iv.mpf, iv.mpc
K = 1400
dims = (40, 16, 8)
scale = 1 << 28
centers = ('6.0209489046975966549025115216121',
           '10.24377030416655455213775747911',
           '12.988098012312422507453109789563')
den = 1 << K
logs = [iv.log(2*j+1) for j in range(K)]
weights, cumulative = [], 0
for j in range(K):
    cumulative += comb(K, j)
    weights.append((-1)**j * Q(den-cumulative)/den)

def beta_polynomial(s, derivative=0):
    return sum(w*iv.exp(-s*l)*(-l)**derivative for w,l in zip(weights, logs))

def tail(sigma, T):
    # Euler-transformation error from the integral for Gamma(s) beta(s).
    return (1+T/sigma)*iv.exp(iv.pi*T/2)/den

heights, residues = [], []
for center in centers:
    t = Q(center)
    s = Z(Q('0.5'), t)
    e = tail(Q('0.39'), 14)
    value_upper = abs(beta_polynomial(s))+e
    derivative_lower = abs(beta_polynomial(s,1))-10*e
    second_upper = K*iv.log(2*K)**2+200*e
    radius = Q('1e-20')
    assert value_upper+second_upper*radius**2/2 < derivative_lower*radius
    h = t+Q([-1,1])*radius
    heights.append(h)
    beta_shift = abs(beta_polynomial(Z(Q('2.5'),-h)))+Q([-1,1])*e
    beta_prime = abs(beta_polynomial(Z(Q('0.5'),h),1))+Q([-1,1])*10*e
    geom = abs(Z(Q('-0.25'),h/2))*abs(Z(Q('0.75'),h/2))
    residue = (2**Q('-0.25')*abs(iv.gamma(Z(Q('0.75'),h/2)))*
               (4/iv.pi)**2*geom*beta_shift/beta_prime)
    residues.append(residue)
    print('zero', h, 'residue modulus', residue, flush=True)

def quantize(x):
    # Float supplies only a guessed integer. The interval certifies it.
    t = round(float(x.mid)*scale)
    assert abs(x*scale-t) < Q('0.501')
    return t

def rows(h, powers, magnitudes):
    real, imag = [], []
    for v in powers:
        row = [iv.exp(Z(Q(0),-v*h*l))*weight
               for l,weight in zip(logs,magnitudes)]
        real.append([quantize(z.real) for z in row])
        imag.append([quantize(z.imag) for z in row])
    return np.array(real,dtype='int64'), np.array(imag,dtype='int64')

a,b,c = dims
ar,ai = rows(heights[0],range(a),
             [w*iv.exp(-l/2) for w,l in zip(weights,logs)])
br,bi = rows(heights[1],range(1-b,b),[1]*K)
cr,ci = rows(heights[2],range(1-c,c),[1]*K)
Breal = ((br[:,None,:]*cr-bi[:,None,:]*ci+scale//2)//scale).reshape(-1,K)
Bimag = ((br[:,None,:]*ci+bi[:,None,:]*cr+scale//2)//scale).reshape(-1,K)
# The exact complex errors for the first weighted factor and combined second
# factor are <1/scale and <3/scale respectively, by the preceding .501 test.
# Each component of each integer matrix product (including the final sum)
# is bounded using the l1 mass of the first factor.
mass = 1+isqrt(2*K)+1
assert 2*(scale*mass+K)*(scale+3) < 2**63
real = ar@Breal.T-ai@Bimag.T
imag = ar@Bimag.T+ai@Breal.T
error = (Q(K)*(1+Q(3)/scale)+3*mass)/scale
max_height = sum((d-1)*h for d,h in zip(dims,heights))
series_error = tail(Q('.5'),max_height)
assert series_error < Q('1e-50')
assert error < Q('0.000007')
count, direct, minimum, smallest_freq = 0, 0, None, None
for i in range(a):
    for j in range(1-b,b):
        for k in range(1-c,c):
            if (i,j,k) <= (0,0,0):
                continue
            t = i*heights[0]+j*heights[1]+k*heights[2]
            distance = abs(t).a
            assert distance > 0
            if smallest_freq is None or distance < smallest_freq:
                smallest_freq = distance
            if abs(i)+abs(j)+abs(k) == 1:
                continue
            count += 1
            index = (j+b-1)*(2*c-1)+k+c-1
            x,y = int(real[i,index]),int(imag[i,index])
            approx_lower = Q(isqrt(x*x+y*y))/scale**2-error-series_error
            if approx_lower < Q('0.0001'):
                direct += 1
                lower = (abs(beta_polynomial(Z(Q('.5'),t)))-series_error).a
            else:
                lower = approx_lower.a
            if minimum is None or lower < minimum:
                minimum = lower

assert count == ((2*a-1)*(2*b-1)*(2*c-1)-1)//2-3
assert minimum > Q('0.00001955')
bound = sum(2*r*iv.cos(iv.pi/(d+1)) for d,r in zip(dims,residues))
assert bound > Q('0.57525873')
print('frequency checks:',count, 'second evaluations:',direct)
print('smallest modulus lower bound:',minimum)
print('smallest frequency spacing lower bound:',smallest_freq)
print('Toeplitz lower bound (both signs):',bound)

# Squared l1 norm of the normalized sine eigenvector of the tensor product.
peak = Q(1)
for dimension in dims:
    angle = iv.pi/(2*(dimension+1))
    peak *= Q(2)/(dimension+1)*(iv.cos(angle)/iv.sin(angle))**2
excess = (bound-Q('0.57'))/peak
assert bound > Q('0.57525873383') and excess > Q('0.0000016174')
print('squared l1 eigenvector norm:',peak)
print('lower bound for weighted excess:',excess)
