"""Numerical Schur bounds for the full even odd-character Weil operator.

The comparison inequalities are proved in the accompanying note.  This script
uses high precision floating arithmetic, not interval arithmetic; its output
is an exploratory calculation until independently enclosed.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'rh_breakthrough'))
import prolate_probe as pp


def prime_powers(c, q):
    chi = (lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0) if q == 4 else (lambda n: 1 if n % 3 == 1 else -1 if n % 3 == 2 else 0)
    primes = []
    for p in range(2, c + 1):
        if all(p % d for d in range(2, int(p ** .5) + 1)):
            n, k = p, 1
            while n < c:
                if chi(p):
                    primes.append((n, mp.log(n), chi(p) ** k * mp.log(p) / mp.sqrt(n)))
                n *= p
                k += 1
    return primes


def components(c, q, Z):
    L = mp.log(c)
    omega = 2 * mp.pi / L
    alpha = mp.mpf(3) / 4
    pr = prime_powers(c, q)
    # At the integer Fourier frequencies exp(i omega n L)=1.
    def tail(b):
        t1 = t2 = mp.mpc(0)
        for k in range(10000):
            d = 2 * (alpha + k) - 1j * b
            e = mp.exp(-2 * (alpha + k) * L)
            z = e / d
            t1 += z
            t2 += e * (L / d + 1 / d ** 2)
            if abs(z) < mp.eps * mp.mpf('.001'):
                return t1, t2
        raise ArithmeticError('tail series did not converge')

    h, A, diagonal = [], [], []
    for n in range(Z + 1):
        b = omega * n
        t1, t2 = tail(b)
        dg = mp.digamma(alpha + 1j * b / 2)
        h.append(mp.log(q / mp.pi) + mp.re(dg))
        aa = mp.im(dg) / 2 - mp.im(t1)
        ps = sum(W * mp.sin(b * y) for _, y, W in pr)
        A.append(aa + ps)
        diag = h[-1] + 2 * mp.re(t1) + (mp.re(mp.polygamma(1, alpha + 1j*b/2))/2 - 2*mp.re(t2))/L
        diag += sum(-2*W*(1-y/L)*mp.cos(b*y) for _, y, W in pr)
        if n:
            diag += A[-1] / (mp.pi * n)
        diagonal.append(diag)
    return L, pr, h, A, diagonal


def even_entry(m, n, A, diagonal):
    if n == m:
        return diagonal[n]
    if n < m:
        m, n = n, m
    scale = mp.sqrt(2) if m == 0 else mp.mpf(2)
    return scale / mp.pi * (n*A[n]-m*A[m]) / (n*n-m*m)


def schur_prime_bound(c, pr, theta_L):
    """Positive cosh weight; maxima occur at one-sided shift thresholds.

    Integer comparisons decide which summands exist, including both one-sided
    endpoint values as an upper bound.  Coordinates are t=log(k)-L/2 or its
    negative.  No floating comparison decides interval membership.
    """
    L = mp.log(c)
    theta = mp.mpf(theta_L) / L
    ks = sorted({1, c} | {n for n, _, _ in pr})
    vals = []
    for k in ks:
        t = mp.log(k) - L/2
        val = mp.mpf(0)
        for n, y, W in pr:
            if k*n <= c:
                val += abs(W)*mp.cosh(theta*(t+y))
            if k >= n:
                val += abs(W)*mp.cosh(theta*(t-y))
        vals.append((k, val/mp.cosh(theta*t)))
    # Reflection supplies the other thresholds and leaves the ratio unchanged.
    return max(x[1] for x in vals), vals


def tail_gram_bound(M, Z, J, beta_Z, C):
    """PSD bound on sum_{n>Z} b_n b_n^T/(h_n-B).

    b_n is the exact head-to-tail column.  Geometric series plus weighted
    Cauchy--Schwarz retain boundary moment directions; the discarded remainder
    is bounded by a scalar multiple of the identity.
    """
    r = mp.mpf(M)/Z
    pref = 4/(mp.pi**2*(1-r*r)*beta_Z)
    return pref, r


def run(c=14, q=4, M=60, factor=8, J=24, dps=90, theta_L='2.9', K=56):
    mp.mp.dps = dps
    start = time.monotonic()
    Z = factor*M
    L, pr, h, aa, diag = components(c, q, Z+1)
    B, ratios = schur_prime_bound(c, pr, theta_L)
    beta = h[M+1]-B
    beta_Z = h[Z+1]-B
    if beta <= 0:
        raise ValueError(f'tail diagonal lower bound is negative: {beta}')
    print('components', c, M, 'seconds', round(time.monotonic()-start,1), 'B',mp.nstr(B,8),'beta',mp.nstr(beta,8), flush=True)
    A = mp.matrix(M+1)
    for m in range(M+1):
        for n in range(m,M+1):
            A[m,n]=A[n,m]=even_entry(m,n,aa,diag)
    X = mp.matrix(M+1,Z-M)
    for n in range(M+1,Z+1):
        denom = mp.sqrt(h[n]-B)
        for m in range(M+1):
            X[m,n-M-1] = even_entry(m,n,aa,diag)/denom
    Kschur = X*X.T
    print('prefix Gram', round(time.monotonic()-start,1), flush=True)
    C = mp.pi/4 + sum(abs(W) for _, _, W in pr)
    pref,r = tail_gram_bound(M,Z,J,beta_Z,C)
    boundary_terms=[]
    for j in range(J):
        u = mp.matrix([(1 if m==0 else mp.sqrt(2))*(mp.mpf(m)/M)**(2*j) for m in range(M+1)])
        v = mp.matrix([u[m]*m*aa[m]/M for m in range(M+1)])
        cu = pref*C*C*r**(2*j)/(Z*(2*j+1))
        cv = pref*r**(2*j+2)/(Z*(2*j+3))
        Kschur += cu*(u*u.T)+cv*(v*v.T)
        boundary_terms.append((cu,cv))
    remainder = pref*(2*M+1)*C*C/Z*r**(2*J)/(1-r*r)*(1/(mp.mpf(2*J+1))+r*r/mp.mpf(2*J+3))
    Kschur += remainder*mp.eye(M+1)
    S = A-Kschur
    SE, SV = mp.eigsy(S)
    AE, AV = mp.eigsy(A)
    # Kschur is PSD; trace is a safe upper bound on its operator norm.
    traceK = sum(Kschur[n,n] for n in range(M+1))
    if SE[1] > 0:
        t = min(beta/4, SE[1]/(2+2*traceK/beta))
        # For t <= beta/2, K(t)-K(0) <= 2t K(0)/beta.
        check_margin = SE[1]-t*(1+2*traceK/beta)
    else:
        t = None
        check_margin = None
    lower0 = min(mp.mpf(0),SE[0])
    ps = pp.prolate(c,q,K,modes=(1,))[0]
    w = pp.arithmetic_projection(c,q,M,ps['coeff'])
    projected_norm = mp.norm(w)
    w /= projected_norm
    energy = (w.T*A*w)[0]
    overlap = abs((AV[:,0].T*w)[0])
    finite_distance = mp.sqrt(max(mp.mpf(0),2-2*overlap))
    finite_R = (energy-AE[0])/(AE[1]-AE[0])
    # Full lambda_0 <= AE[0].  Full lambda_1 >= t from the inertia bound.
    gap_lower = t-AE[0] if t is not None else None
    R_upper = (energy-lower0)/gap_lower if gap_lower is not None and gap_lower>0 else None
    result = dict(c=c,q=q,M=M,Z=Z,J=J,K=K,dps=dps,theta_L=theta_L,
        B=str(B),beta=str(beta),beta_Z=str(beta_Z),tail_remainder_I=str(remainder),
        prime_schur_ratios=[(k,str(v)) for k,v in ratios],
        S_low_eigenvalues=[str(SE[j]) for j in range(min(8,M+1))],
        A_low_eigenvalues=[str(AE[j]) for j in range(min(8,M+1))],
        trace_K=str(traceK),lower_lambda0=str(lower0),
        lower_lambda1=str(t),inertia_margin=str(check_margin),gap_lower=str(gap_lower),
        projected_norm=str(projected_norm),trial_energy=str(energy),
        finite_distance=str(finite_distance),finite_R=str(finite_R),
        continuum_R_upper=str(R_upper),continuum_distance_upper=str(mp.sqrt(2*R_upper) if R_upper is not None else None),
        seconds=time.monotonic()-start,
        status='exploratory_high_precision_not_interval_certified')
    dest=Path(__file__).with_name(f'continuum_q{q}_c{c}_M{M}_Z{Z}_J{J}_p{dps}.json')
    dest.write_text(json.dumps(result,indent=2))
    vectors=dict(S_vectors=[[str(SV[i,j]) for j in range(M+1)] for i in range(M+1)],
        S_values=[str(x) for x in SE],w=[str(x) for x in w],
        prolate_coeff=[str(x) for x in ps['coeff']])
    dest.with_name(dest.stem+'_vectors.json').write_text(json.dumps(vectors))
    print(json.dumps({k:result[k] for k in ['S_low_eigenvalues','A_low_eigenvalues','finite_R','continuum_R_upper','continuum_distance_upper','seconds']},indent=2),flush=True)
    return result


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--c',type=int,default=14)
    p.add_argument('--q',type=int,default=4)
    p.add_argument('--M',type=int,default=60)
    p.add_argument('--factor',type=int,default=8)
    p.add_argument('--J',type=int,default=24)
    p.add_argument('--dps',type=int,default=90)
    p.add_argument('--theta-L',default='2.9')
    p.add_argument('--K',type=int,default=56)
    run(**vars(p.parse_args()))
