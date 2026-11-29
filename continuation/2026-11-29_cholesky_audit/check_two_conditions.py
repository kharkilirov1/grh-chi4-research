import csv, json, math
from pathlib import Path
import mpmath as mp
HERE=Path(__file__).resolve().parent
SOURCE_CSV=HERE.parent/'2026-11-29_multiview_audit'/'witness_norms_10000.csv'
mp.mp.dps=60
Ds=[10,20,50,100,200,400,1000,10000]
Dmax=max(Ds)
spf=list(range(Dmax+1))
for p in range(2,math.isqrt(Dmax)+1):
    if spf[p]==p:
        for n in range(p*p,Dmax+1,p):
            if spf[n]==n: spf[n]=p
mu=[1]*(Dmax+1)
lam=[mp.mpf(0)]*(Dmax+1)
for n in range(2,Dmax+1):
    rem=n; fac=[]; square=False
    while rem>1:
        p=spf[rem]; e=0
        while rem%p==0: rem//=p; e+=1
        fac.append(p)
        if e>1: square=True
    mu[n]=0 if square else (-1)**len(fac)
    if len(fac)==1: lam[n]=mp.log(fac[0])
chi=lambda n: 0 if n%2==0 else (1 if n%4==1 else -1)
with SOURCE_CSV.open() as f:
    stored={int(r['D']):r for r in csv.DictReader(f)}
rows=[]
for D in Ds:
    L=mp.log(D)
    A=mp.pi/4*mp.fsum(mu[n]*chi(n)*(1-mp.log(n)/L)/n for n in range(1,D+1))
    H=mp.fsum(chi(n)*lam[n]/n for n in range(2,D+1))
    psi=mp.fsum(chi(n)*lam[n] for n in range(2,D+1))
    b=A-1-H/L
    prefix=mp.mpf(0); q=[]
    for r in range(2,D+1):
        q.append((H-prefix)/L)
        prefix+=chi(r)*lam[r]/r
    sumq=mp.fsum(q); mean=sumq/(D-1)
    qsq=mp.fsum(x*x for x in q)
    I1=mp.fsum((x+b)**2 for x in q)
    var=mp.fsum((x-mean)**2 for x in q)
    cross=2*b*sumq
    psi_prefix=mp.mpf(0); core=mp.mpf(0)
    for m in range(1,D):
        psi_prefix+=chi(m)*lam[m]
        core+=psi_prefix**2/(m*(m+1)*L**2)
    smallcell_mean=1+D*b+psi/L
    smallcell_error=(smallcell_mean-1)**2/D
    assert abs(mean-(psi-H)/((D-1)*L))<mp.mpf('1e-50')
    assert abs(I1-(var+(D-1)*(b+mean)**2))<mp.mpf('1e-50')
    assert abs(I1-(qsq+cross+(D-1)*b*b))<mp.mpf('1e-50')
    assert abs((A-1)**2+I1-core-smallcell_error)<mp.mpf('1e-50')
    # Independent short formula for R(M) against the first-moment/convolution expression.
    def RR(M): return mp.pi/4-mp.fsum(mp.mpf(chi(m))/m for m in range(1,M))
    direct=mp.fsum(mu[n]*chi(n)*(1-mp.log(n)/L)/n*RR((D+n)//n) for n in range(1,D+1))
    assert abs(direct-b)<mp.mpf('1e-50')
    row=dict(D=D, B1_squared=A*A, B_boundary=b, q_squared=qsq,
             D_boundary_squared=D*b*b, actual_constant_contribution=(D-1)*b*b,
             cross_term=cross, I1=I1, q_mean=mean, q_variance=var,
             centered_constant_contribution=(D-1)*(b+mean)**2,
             core_error=core, projection_smallcell_mean=smallcell_mean,
             projection_smallcell_error=smallcell_error,
             J_stored=stored[D]['J'])
    row={k:mp.nstr(v,25) if isinstance(v,mp.mpf) else v for k,v in row.items()}
    rows.append(row)
    print(json.dumps(row))
(HERE/'two_conditions_checks.json').write_text(json.dumps({'precision_dps':60,'notes':'Algebraic formulas checked to 50 decimal digits with mpmath. This is high-precision numerical evidence, not interval certification. J is copied from existing diagnostic CSV.','rows':rows},indent=2)+'\n')
