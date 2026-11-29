"""Finite independent tail-coordinate checks. All output is diagnostic.

No full Gram matrix is recomputed. Saved full J is used to subtract a finite
Cholesky prefix. R(k) is initialized with 70-digit digamma at the far end and
continued backwards in long double.
"""
from pathlib import Path
import csv, json, math
import numpy as np
import mpmath as mp

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
mp.mp.dps=70
ld=np.longdouble

def chi(n): return (0,1,0,-1)[n%4]

def mobius(n):
    p,v=2,1
    while p*p<=n:
        if n%p==0:
            n//=p;v=-v
            if n%p==0:return 0
        p+=1
    return -v if n>1 else v

def lam(n):
    if n<2:return ld(0)
    p=2
    while p*p<=n and n%p:p+=1
    if p*p>n:p=n
    t=n
    while t%p==0:t//=p
    return np.log(ld(p))*chi(n) if t==1 else ld(0)

rows={int(row['D']):row for row in csv.DictReader((BASE/'2026-11-29_multiview_audit/witness_norms_10000.csv').open())}
out=[]
for D in [10,20,50,100,200,400]:
    L=np.log(ld(D));R0=math.isqrt(D**3)
    if R0*R0<D**3:R0+=1
    maxr=R0+2
    qodd=maxr+1
    if qodd%2==0:qodd+=1
    end=mp.mpf(chi(qodd))/4*(mp.digamma(mp.mpf(qodd+2)/4)-mp.digamma(mp.mpf(qodd)/4))
    tail=np.zeros(maxr+2,dtype=ld)
    tail[maxr+1]=ld(str(end))
    for k in range(maxr,0,-1):tail[k]=tail[k+1]+ld(chi(k))/k
    r=np.arange(1,maxr+1,dtype=np.int64)
    coeff={n:ld(mobius(n)*chi(n))*(1-np.log(ld(n))/L) for n in range(1,D+1) if mobius(n)*chi(n)}
    B=np.zeros(maxr+1,dtype=ld)
    F=np.zeros(maxr+1,dtype=ld)
    for n,c in coeff.items():
        B[1:]+=c/n*tail[(r+n-1)//n]
        F[1:]+=c*((((r//n)%4)==1)|(((r//n)%4)==2))
    q=np.zeros(D+2,dtype=ld)
    for k in range(D,1,-1):q[k]=q[k+1]+lam(k)/(k*L)
    b=B[D+1];qv=q[2:D+1]
    J=ld(rows[D]['J']);A=ld(rows[D]['A'])
    I1=np.sum(B[2:D+1]**2)
    I2=np.sum(B[D+1:R0]**2)
    coord_tail=J-np.sum(B[1:R0]**2)
    R=R0-1
    m=np.arange(1,R,dtype=np.int64)
    weight=1/(m.astype(ld)*(m+1))
    physical=J-np.sum(F[1:R]**2*weight)
    mean_integral=A-np.sum(F[1:R]*weight)
    boundary=R*mean_integral**2
    record={
        'D':D,'R0':R0,'J':float(J),'B1_squared':float(B[1]**2),
        'q_squared_sum':float(np.sum(qv**2)), 'b':float(b),
        'D_b_squared':float(D*b*b),'actual_constant_component':float((D-1)*b*b),
        'cross_term':float(2*b*np.sum(qv)),'I1':float(I1),'I2':float(I2),
        'coordinate_tail_r_ge_R0':float(coord_tail),
        'physical_tail_x_le_1_over_R0_minus_1':float(physical),
        'boundary_mean_squared':float(boundary),
        'tail_identity_error':float(physical-coord_tail-boundary),
        'core_identity_max_error':float(np.max(np.abs(B[2:D+1]-(qv+b)))),
        'B1_A_error':float(B[1]-A),
        'q_mean':float(np.mean(qv)),
        'centered_variance':float(np.sum((qv-np.mean(qv))**2)),
        'shifted_mean_energy':float((D-1)*(b+np.mean(qv))**2),
        'tail_if_r_gt_R0':float(coord_tail-B[R0]**2),
        'tail_if_r_ge_R0_minus_1':float(coord_tail+B[R0-1]**2),
    }
    assert abs(record['tail_identity_error'])<1e-11
    assert record['core_identity_max_error']<1e-12
    assert abs(record['B1_A_error'])<1e-12
    out.append(record)
    print(json.dumps(record),flush=True)
(HERE/'root_numeric_checks.json').write_text(json.dumps({'status':'finite checks passed','rigorous_intervals':False,'records':out},indent=2)+'\n')
