"""Independent arithmetic images of odd prolate modes versus a Weil minimizer.

Prolate modes come from the Legendre tridiagonal differential operator.
The arithmetic image is projected by exact polynomial Mellin integrals.
All numerical work uses arbitrary precision; this is not an interval certificate.
"""
from pathlib import Path
import sys,json,time,argparse
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'rh_followup/spectral'))
import analytic_engine as ae

def legendre_coeffs(degree):
    ps=[[mp.mpf(1)],[mp.mpf(0),mp.mpf(1)]]
    for n in range(1,degree):
        p=[mp.mpf(0)]*(n+2)
        for j,v in enumerate(ps[-1]):p[j+1]+=(2*n+1)*v/(n+1)
        for j,v in enumerate(ps[-2]):p[j]-=n*v/(n+1)
        ps.append(p)
    return ps[:degree+1]

def prolate(c,q,K,modes=(1,5,9)):
    b=2*mp.pi*c/q
    A=mp.matrix(K)
    link=lambda l:(l+1)/mp.sqrt((2*l+1)*(2*l+3))
    for k in range(K):
        l=2*k+1
        A[k,k]=l*(l+1)+b*b*(link(l)**2+link(l-1)**2)
        if k+1<K:A[k,k+1]=A[k+1,k]=b*b*link(l)*link(l+1)
    E,V=mp.eigsy(A)
    P=legendre_coeffs(2*K-1);out=[]
    for mode in modes:
        ix=(mode-1)//2
        coeff=[mp.mpf(0)]*(2*K)
        for k in range(K):
            l=2*k+1;scale=V[k,ix]*mp.sqrt(mp.mpf(2*l+1)/2)
            for j,x in enumerate(P[l]):coeff[j]+=scale*x
        if coeff[1]<0:coeff=[-x for x in coeff]
        out.append(dict(mode=mode,energy=E[ix],coeff=coeff,tail_legendre=abs(V[K-1,ix])))
    return out

def arithmetic_projection(c,q,N,coeff):
    L=mp.log(c);lam=mp.sqrt(c)
    chi=lambda j:((1 if j%4==1 else -1 if j%4==3 else 0) if q==4 else (1 if j%3==1 else -1 if j%3==2 else 0))
    out=[]
    # Swap the finite character sum and the polynomial Mellin integral.
    # Integer powers are accumulated exactly before conversion to mp.
    moments={k:mp.mpf(sum(chi(j)*j**k for j in range(1,int(c)+1)))/mp.mpf(c)**k for k,a in enumerate(coeff) if a}
    for n in range(N+1):
        s=mp.mpf('.5')+2j*mp.pi*n/L
        ds=sum(chi(j)*mp.power(j,-s) for j in range(1,int(c)+1) if chi(j))
        full=sum(coef/(s+k) for k,coef in enumerate(coeff) if coef)
        lower=sum(coef*moments[k]/(s+k) for k,coef in enumerate(coeff) if coef)
        total=mp.power(lam,s)*(ds*full-mp.power(c,-s)*lower)
        out.append((-1)**n*mp.sqrt(mp.mpf(1 if n==0 else 2)/L)*mp.re(total))
    return mp.matrix(out)

def run(c,q,N,K,dps):
    t=time.monotonic();mp.mp.dps=dps
    ps=prolate(c,q,K)
    candidates=[]
    for p in ps:
        w=arithmetic_projection(c,q,N,p['coeff']);w/=mp.norm(w);candidates.append(w)
    d=ae.assemble(c,N,q,dps);Q=d['Qev'];eps=d['eps0'];gap=d['eigenvalues'][1]-eps
    v=mp.matrix([d['xi'][N]]+[mp.sqrt(2)*d['xi'][N+n] for n in range(1,N+1)])
    records=[]
    for p,w in zip(ps,candidates):
        energy=(w.T*Q*w)[0];overlap=abs((v.T*w)[0])
        records.append(dict(mode=p['mode'],prolate_energy=str(p['energy']),prolate_tail=str(p['tail_legendre']),rayleigh=str(energy),energy_over_eps=str(energy/eps),overlap=str(overlap),distance=str(mp.sqrt(max(0,2-2*overlap))),perp_norm=str(mp.sqrt(max(0,1-overlap**2))),residual_over_gap=str(mp.norm(Q*w-energy*w)/gap),energy_excess_over_gap=str((energy-eps)/gap),w=[str(x) for x in w]))
    reduced=[]
    basis=[]
    for k,w in enumerate(candidates):
        u=mp.matrix(w)
        for b in basis:u-=b*(b.T*u)[0]
        u/=mp.norm(u);basis.append(u)
        if len(basis)<2:continue
        B=mp.matrix(N+1,len(basis))
        for j,b in enumerate(basis):
            for i in range(N+1):B[i,j]=b[i]
        R=B.T*Q*B;ee,vv=mp.eigsy(R);w=B*vv[:,0];overlap=abs((v.T*w)[0])
        reduced.append(dict(modes=[p['mode'] for p in ps[:k+1]],rayleigh=str(ee[0]),energy_over_eps=str(ee[0]/eps),distance=str(mp.sqrt(max(0,2-2*overlap))),residual_over_gap=str(mp.norm(Q*w-ee[0]*w)/gap),energy_excess_over_gap=str((ee[0]-eps)/gap),w=[str(x) for x in w]))
    rec=dict(c=c,q=q,N=N,K=K,dps=dps,eps=str(eps),gap=str(gap),modes=records,reduced=reduced,v=[str(x) for x in v],seconds=time.monotonic()-t)
    Path(__file__).with_name(f'q{q}_c{c}_N{N}_K{K}_p{dps}.json').write_text(json.dumps(rec,indent=2))
    print('q',q,'c',c,'N',N,'K',K,'seconds',round(rec['seconds'],2),flush=True)
    for row in records+reduced:
        print({key:(row[key] if key in ['mode','modes'] else mp.nstr(mp.mpf(row[key]),9)) for key in row if key in ['mode','modes','distance','prolate_tail','energy_over_eps','residual_over_gap','energy_excess_over_gap']},flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--configs',nargs='*',default=['6:4:40:36:100','10:4:40:40:110','14:4:40:44:120']);a=p.parse_args()
    for s in a.configs:run(*map(int,s.split(':')))
