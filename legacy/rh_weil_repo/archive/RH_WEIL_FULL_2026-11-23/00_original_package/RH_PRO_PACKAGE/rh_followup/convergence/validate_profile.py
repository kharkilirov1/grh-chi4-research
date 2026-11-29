"""Cross-character test of the independently derived q/(16*pi*c) correction.

Uses the analytic corrected matrix. The L-function is only used for validation,
never for matrix assembly or selection of the minimum eigenvector.
"""
import sys, json, time
from pathlib import Path
import mpmath as mp
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/'rh_followup/spectral'))
import analytic_engine as ae
import rh_corrected_engine as ce
ZS = ['0','0.7','1.4','2','3.1','4.3','7.5','8.6','1j','2j','5j','3+1j','5+2j','8+1j']
def parse(s):
    a = complex(s)
    return mp.mpc(str(a.real),str(a.imag))
def txt(z):
    return [str(mp.re(z)),str(mp.im(z))]
def run(q,c,N,dps):
    start=time.monotonic();d=ae.assemble(c,N,q,dps)
    ch=[0,1,0,-1] if q==4 else [0,1,-1]
    def target(z):
        s=mp.mpf('.5')+1j*z
        return (mp.mpf(q)/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,ch)
    f2=ce.centered_transform(2,d);t2=target(2)
    F=lambda z:ce.centered_transform(z,d)/f2
    T=lambda z:target(z)/t2
    # Predicted coefficient is specified before comparing the target values.
    predicted=mp.mpf(q)/(16*mp.pi*c)
    fitted=-mp.log(mp.re(F(0)/T(0)))/4
    vals={};raw=0;known=0;fit=0
    for zs in ZS:
        z=parse(zs);f=F(z);t=T(z)
        er=abs(f-t);ek=abs(f*mp.exp(-predicted*(z*z-4))-t);ef=abs(f*mp.exp(-fitted*(z*z-4))-t)
        vals[zs]=dict(F=txt(f),Lambda=txt(t),error=str(er),predicted_error=str(ek),fitted_error=str(ef))
        raw=max(raw,er);known=max(known,ek);fit=max(fit,ef)
    guess=('5.9','6.1') if q==4 else ('8','8.1')
    gamma=mp.findroot(lambda z:mp.re(target(z)),tuple(map(mp.mpf,guess)))
    def si(x):return mp.sin(x)/x if x else mp.mpf(1)
    L=d['L'];w=2*mp.pi/L
    ell=mp.matrix([mp.sqrt(L)*si(gamma*L/2)]+[(-1)**n*mp.sqrt(L/2)*(si((gamma+w*n)*L/2)+si((gamma-w*n)*L/2)) for n in range(1,N+1)])
    h=mp.lu_solve(d['Qev'],ell)
    row=dict(q=q,c=c,N=N,dps=dps,eps=str(d['eps0']),gap=str(d['eigenvalues'][1]-d['eigenvalues'][0]),alpha_predicted=str(predicted),alpha_fitted=str(fitted),alpha_ratio=str(fitted/predicted),max_raw=str(raw),max_predicted=str(known),max_fitted=str(fit),dual_norm=str(mp.norm(h)),values=vals,xi=[str(v) for v in d['xi']],seconds=time.monotonic()-start)
    path=Path(__file__).with_name(f'q{q}_c{c}_N{N}_p{dps}.json');path.write_text(json.dumps(row,indent=2))
    print(json.dumps({k:v for k,v in row.items() if k not in ['values','xi']}),flush=True)
if __name__=='__main__':
    configs=[tuple(map(int,s.split(':'))) for s in sys.argv[1:]] or [(3,10,60,80),(3,15,60,80),(3,21,60,90),(4,21,90,90),(4,30,90,100),(4,40,90,110)]
    for config in configs:run(*config)
