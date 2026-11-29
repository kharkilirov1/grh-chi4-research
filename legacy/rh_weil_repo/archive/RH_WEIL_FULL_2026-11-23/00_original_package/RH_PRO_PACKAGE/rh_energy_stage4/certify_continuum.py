"""Outward interval certificate for a continuum even-sector Schur comparison.

No numerical eigenvalue is trusted.  The finite prefix Gram product is computed
with exact integers, its input error is bounded in operator norm, and two
interval LDL decompositions certify spectral counts for the infinite operator.
"""
from pathlib import Path
from fractions import Fraction
import argparse
import json
import time
import mpmath as mp

iv = mp.iv


def bernoulli_numbers(n):
    out = [Fraction(1)]
    from math import comb
    for m in range(1,n+1):
        out.append(-sum(Fraction(comb(m+1,k))*out[k] for k in range(m))/Fraction(m+1))
    return out


def rat(x):
    return iv.mpf(x.numerator)/x.denominator


def dyadic_floor(v, scale):
    sign, mantissa, exponent, _ = v
    n = (-mantissa if sign else mantissa)*scale
    return n*(1 << exponent) if exponent >= 0 else n//(1 << -exponent)


def dyadic_ceil(v, scale):
    sign, mantissa, exponent, _ = v
    n = (-mantissa if sign else mantissa)*scale
    return n*(1 << exponent) if exponent >= 0 else -((-n)//(1 << -exponent))


def outer(x, digits=40):
    H=10**digits
    return [str(Fraction(dyadic_floor(x._mpi_[0],H),H)),
            str(Fraction(dyadic_ceil(x._mpi_[1],H),H))]


def upper_rational(x, digits):
    H=10**digits
    return Fraction(dyadic_ceil(x._mpi_[1],H),H)


def lower_rational(x, digits):
    H=10**digits
    return Fraction(dyadic_floor(x._mpi_[0],H),H)


def digest(x, terms, shift, Bs):
    """psi and psi' from Euler--Maclaurin, with explicit absolute remainders.

    For Re(w)>0 after terms B_(2k), k=1..J, use
      |R_psi| <= |B_(2J)| / (2J Re(w)^(2J)),
      |R_psi'| <= |B_(2J)| / Re(w)^(2J+1).
    These follow from the periodic Bernoulli remainder integral.
    """
    w=x+shift
    psi=iv.ln(w)-1/(2*w)
    trig=1/w+1/(2*w*w)
    for k in range(1,terms+1):
        b=rat(Bs[2*k])
        psi -= b/(2*k*w**(2*k))
        trig += b/w**(2*k+1)
    b=abs(rat(Bs[2*terms]))
    e0=b/(2*terms*w.real**(2*terms))
    e1=b/w.real**(2*terms+1)
    for j in range(shift):
        psi -= 1/(x+j)
        trig += 1/(x+j)**2
    psi += iv.mpc(iv.mpf([-1,1])*e0,iv.mpf([-1,1])*e0)
    trig += iv.mpc(iv.mpf([-1,1])*e1,iv.mpf([-1,1])*e1)
    return psi,trig


def components(c,q,Z,theta_L,terms=48,shift=160,tail_terms=70,step_bound=0):
    from math import isqrt
    alpha=iv.mpf(3)/4
    L=iv.ln(c)
    omega=2*iv.pi/L
    chi=(lambda n: 1 if n%4==1 else -1 if n%4==3 else 0) if q==4 else (lambda n: 1 if n%3==1 else -1 if n%3==2 else 0)
    pr=[]
    for p in range(2,c):
        if all(p%d for d in range(2,isqrt(p)+1)):
            n,k=p,1
            while n<c:
                if chi(p):
                    pr.append((n,iv.ln(n),chi(p)**k*iv.ln(p)/iv.sqrt(n)))
                n*=p;k+=1
    theta=rat(Fraction(theta_L))/L
    candidates=[]
    for k in sorted({1,c}|{n for n,_,_ in pr}):
        t=iv.ln(k)-L/2
        total=iv.mpf(0)
        for n,y,W in pr:
            if k*n<=c:
                total += abs(W)*(iv.exp(theta*(t+y))+iv.exp(-theta*(t+y)))/2
            if k>=n:
                total += abs(W)*(iv.exp(theta*(t-y))+iv.exp(-theta*(t-y)))/2
        denom=(iv.exp(theta*t)+iv.exp(-theta*t))/2
        candidates.append(total/denom)
    if step_bound:
        from prime_step_bound import step_weight_ratios
        candidates,number_of_steps=step_weight_ratios(c,[(n,abs(W)) for n,_,W in pr],step_bound)
        print('step Schur partition',number_of_steps,'intervals',flush=True)
    B_exact=max(upper_rational(x,30) for x in candidates)
    B=rat(B_exact)
    assert all(x <= B for x in candidates)
    Bs=bernoulli_numbers(2*terms)
    es=[iv.exp(-2*(alpha+k)*L) for k in range(tail_terms)]
    dlast=2*(alpha+tail_terms)
    elast=iv.exp(-dlast*L)
    rem1=elast/dlast/(1-iv.exp(-2*L))
    rem2=elast*(L/dlast+1/dlast**2)/(1-iv.exp(-2*L))
    h,aa,diagonal=[],[],[]
    for n in range(Z+1):
        b=omega*n
        dg,tg=digest(iv.mpc(alpha,b/2),terms,shift,Bs)
        t1=t2=iv.mpc(0)
        for k,e in enumerate(es):
            d=iv.mpc(2*(alpha+k),-b)
            t1+=e/d
            t2+=e*(L/d+1/d**2)
        t1 += iv.mpc(iv.mpf([-1,1])*rem1,iv.mpf([-1,1])*rem1)
        t2 += iv.mpc(iv.mpf([-1,1])*rem2,iv.mpf([-1,1])*rem2)
        hn=iv.ln(iv.mpf(q)/iv.pi)+dg.real
        an=dg.imag/2-t1.imag+sum(W*iv.sin(b*y) for _,y,W in pr)
        dn=hn+2*t1.real+(tg.real/2-2*t2.real)/L
        dn+=sum(-2*W*(1-y/L)*iv.cos(b*y) for _,y,W in pr)
        if n:
            dn+=an/(iv.pi*n)
        h.append(hn);aa.append(an);diagonal.append(dn)
    return L,pr,h,aa,diagonal,B,B_exact


def entry(m,n,aa,diag):
    if n==m:return diag[n]
    if n<m:m,n=n,m
    scale=iv.sqrt(2) if m==0 else iv.mpf(2)
    return scale/iv.pi*(n*aa[n]-m*aa[m])/(n*n-m*m)


def ldl_count(A,label):
    n=len(A)
    D=[]
    L=[[iv.mpf(0) for _ in range(n)] for _ in range(n)]
    signs=[]
    for k in range(n):
        d=A[k][k]-sum(L[k][j]*L[k][j]*D[j] for j in range(k))
        if d>0:signs.append(1)
        elif d<0:signs.append(-1)
        else:raise ArithmeticError(f'{label}: undecided LDL pivot {k}: {d}')
        D.append(d)
        L[k][k]=iv.mpf(1)
        for i in range(k+1,n):
            L[i][k]=(A[i][k]-sum(L[i][j]*L[k][j]*D[j] for j in range(k)))/d
    print(label,'negative pivots',signs.count(-1),flush=True)
    return dict(negative=signs.count(-1),positive=signs.count(1),signs=signs)


def run(source,lower0,lower1,dps=120,grid_digits=85,step_bound=0):
    iv.dps=dps
    start=time.monotonic()
    p=Path(source)
    rec=json.loads(p.read_text())
    data=json.loads(p.with_name(p.stem+'_vectors.json').read_text())
    c,q,M,Z,J=[rec[k] for k in ['c','q','M','Z','J']]
    L,pr,h,aa,diag,B,Bexact=components(c,q,Z+1,rec['theta_L'],step_bound=step_bound)
    print('interval components ready',c,M,round(time.monotonic()-start,1),flush=True)
    beta=h[M+1]-B
    betaZ=h[Z+1]-B
    assert beta>0 and betaZ>0
    A=[[entry(m,n,aa,diag) for n in range(M+1)] for m in range(M+1)]
    H=10**grid_digits
    X=[[0]*(Z-M) for _ in range(M+1)]
    max_error_units=0
    for n in range(M+1,Z+1):
        denom=iv.sqrt(h[n]-B)
        for m in range(M+1):
            x=entry(m,n,aa,diag)/denom
            lo=dyadic_floor(x._mpi_[0],H)
            hi=dyadic_ceil(x._mpi_[1],H)
            mid=(lo+hi)//2
            error=max(mid-lo,hi-mid)
            max_error_units=max(max_error_units,error)
            X[m][n-M-1]=mid
    assert max_error_units<=2,('increase precision',max_error_units)
    normX=iv.sqrt(sum(x*x for row in X for x in row))/H
    errX=iv.mpf(max_error_units)/H*iv.sqrt((M+1)*(Z-M))
    gamma=upper_rational(2*normX*errX+errX**2,grid_digits)
    K=[[iv.mpf(0) for _ in range(M+1)] for _ in range(M+1)]
    for m in range(M+1):
        for n in range(m,M+1):
            s=sum(x*y for x,y in zip(X[m],X[n]))
            K[m][n]=K[n][m]=iv.mpf(s)/(H*H)
        K[m][m]+=rat(gamma)
    print('exact integer prefix Gram ready',round(time.monotonic()-start,1),flush=True)
    C=iv.pi/4+sum(abs(W) for _,_,W in pr)
    r=iv.mpf(M)/Z
    pref=4/(iv.pi**2*(1-r*r)*betaZ)
    for j in range(J):
        u=[(iv.mpf(1) if m==0 else iv.sqrt(2))*(iv.mpf(m)/M)**(2*j) for m in range(M+1)]
        v=[u[m]*m*aa[m]/M for m in range(M+1)]
        cu=pref*C*C*r**(2*j)/(Z*(2*j+1))
        cv=pref*r**(2*j+2)/(Z*(2*j+3))
        for m in range(M+1):
            for n in range(m,M+1):
                K[m][n]+=cu*u[m]*u[n]+cv*v[m]*v[n]
                K[n][m]=K[m][n]
    rem=pref*(2*M+1)*C*C/Z*r**(2*J)/(1-r*r)*(1/iv.mpf(2*J+1)+r*r/iv.mpf(2*J+3))
    for m in range(M+1):K[m][m]+=rem
    # A compact diagnostic checkpoint lets a failed enclosure be examined
    # without redoing the analytic tail computation. It is not a certificate.
    if step_bound:
        mp.mp.dps=min(100,dps-10)
        midpoint=lambda z:str(mp.mpf(z._mpi_[0])/2+mp.mpf(z._mpi_[1])/2)
        checkpoint=dict(c=c,q=q,M=M,step_bound=step_bound,
            B_exact=str(Bexact),
            S=[[midpoint(A[m][n]-K[m][n]) for n in range(M+1)] for m in range(M+1)],
            status='diagnostic_midpoints_not_a_certificate')
        p.with_name(p.stem+f'_step{step_bound}_schur_checkpoint.json').write_text(json.dumps(checkpoint))
    s0=rat(Fraction(lower0));t=rat(Fraction(lower1))
    assert t>0 and t<beta and s0<beta
    # For positive shifts: (C_tail-s)^(-1) <= beta/(beta-s) D^(-1).
    # For nonpositive shifts: it is at most D^(-1).
    alpha0=beta/(beta-s0) if s0>0 else iv.mpf(1)
    alpha1=beta/(beta-t)
    L0=[[A[m][n]-alpha0*K[m][n]-(s0 if m==n else 0) for n in range(M+1)] for m in range(M+1)]
    L1=[[A[m][n]-alpha1*K[m][n]-(t if m==n else 0) for n in range(M+1)] for m in range(M+1)]
    count0=ldl_count(L0,'lower lambda0')
    assert count0['negative']==0
    count1=ldl_count(L1,'lower lambda1')
    assert count1['negative']<=1
    w=[iv.mpf(x) for x in data['w']]
    norm2=sum(x*x for x in w)
    energy=sum(w[m]*A[m][n]*w[n] for m in range(M+1) for n in range(M+1))/norm2
    assert energy<t
    R=(energy-s0)/(t-energy)
    assert R>0
    distance=iv.sqrt(2*R)
    result=dict(status='PASS',arithmetic='mpmath.iv plus exact integer Gram product',
        source=p.name,c=c,q=q,M=M,Z=Z,J=J,dps=dps,grid_digits=grid_digits,step_bound=step_bound,
        B_exact=str(Bexact),beta=outer(beta),beta_Z=outer(betaZ),
        integer_prefix_error_bound=str(gamma),tail_remainder_I=outer(rem,70),
        lower_lambda0=lower0,lower_lambda1=lower1,
        inertia_at_lower0=count0,inertia_at_lower1=count1,
        trial_norm_squared=outer(norm2),trial_energy=outer(energy,60),
        continuum_R_upper=outer(R,40),continuum_distance_upper=outer(distance,35),
        scope='full infinite-dimensional even sector; rational cosine trial from stored w; no claim about the odd sector',
        seconds=time.monotonic()-start)
    suffix=f'_step{step_bound}' if step_bound else ''
    out=p.with_name(p.stem+suffix+'_certificate.json')
    out.write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('source')
    ap.add_argument('--lower0',required=True)
    ap.add_argument('--lower1',required=True)
    ap.add_argument('--dps',type=int,default=120)
    ap.add_argument('--grid-digits',type=int,default=85)
    ap.add_argument('--step-bound',type=int,default=0)
    run(**vars(ap.parse_args()))
