"""Direct convolution/explicit-formula checks, separate from moment assembly."""
from pathlib import Path
import sys,json
import mpmath as mp
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT));import rh_corrected_engine as ce
ce.configure(ROOT/'rh_audit_input/rh-weil-project')
import analytic_engine as ae
mp.mp.dps=60

def direct(c,n,m,q):
    L=mp.log(c);a=mp.mpf(1)/4 if q==1 else mp.mpf(3)/4
    an=2*mp.pi*n/L;am=2*mp.pi*m/L
    scale=mp.sqrt((1 if n==0 else 2)*(1 if m==0 else 2))/L
    d0=mp.mpf(n==m)
    def conv(y):
        if not y:return d0
        def integ(w,b):
            return (L-y)*mp.cos(b) if not w else (mp.sin(w*L+b)-mp.sin(w*y+b))/w
        return scale*(integ(an-am,am*y)+integ(an+am,-am*y))/2
    def G(y):return mp.exp(-2*a*y)/(-mp.expm1(-2*y))
    arch=(mp.digamma(a)+mp.log(q/mp.pi))*d0-2*mp.quad(lambda y:G(y)*(conv(y)-d0),[mp.mpf(0),L/2,L])+2*d0*mp.quad(G,[L,mp.inf])
    chi=lambda n:1 if q==1 else ((1 if n%4==1 else -1 if n%4==3 else 0) if q==4 else (1 if n%3==1 else -1 if n%3==2 else 0))
    prime=mp.mpf(0)
    for p in range(2,int(c)+1):
        if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
        k=1;x=p
        while x<=c:
            prime-=2*chi(p)**k*mp.log(p)/mp.sqrt(x)*conv(mp.log(x));k+=1;x*=p
    pole=4*mp.quad(lambda y:mp.cosh(y/2)*conv(y),[0,L]) if q==1 else 0
    return arch+prime+pole

def run():
    entries=[]
    for q,c in [(1,5),(3,6),(4,6)]:
        if q==1:
            z=ce.assemble_zeta(c,12,60);M=z['Qev']
        else:M=ae.assemble(c,4,q,60)['Qev']
        for n,m in [(0,0),(0,1),(0,3),(1,1),(1,2),(2,3),(3,3)]:
            val=direct(c,n,m,q)
            entries.append(dict(q=q,c=c,n=n,m=m,direct=str(val),matrix=str(M[n,m]),error=str(abs(val-M[n,m]))))
    # Independent elementary expression for the scalar correction.
    scalars=[]
    for q in [1,3,4]:
        for c in [3,5,13,30]:
            r=1/mp.sqrt(c)
            if q==1:d=-mp.pi/2-mp.log(2)-mp.log(mp.mpf(c+1)/(c-1))+2*mp.atanh(r)+2*mp.atan(r)
            else:d=mp.pi/2-mp.log(2)+2*mp.log(q)-mp.log(mp.mpf(c+1)/(c-1))+2*mp.atanh(r)-2*mp.atan(r)
            scalars.append(dict(q=q,c=c,error=str(abs(d-ce.correction(c,q)))))
    sectors=[]
    for c in [6,10,14]:
        d=ae.assemble(c,20,4,60,with_odd=True)
        sectors.append(dict(q=4,c=c,N=20,even=str(d['eps0']),odd=str(d['odd_eigenvalues'][0])))
    r=dict(dps=60,entries=entries,scalar_checks=scalars,sectors=sectors,max_entry_error=str(max(mp.mpf(v['error']) for v in entries)),scope='Numerical quadrature at high precision, not interval certification')
    Path(__file__).with_name('independent_checks.json').write_text(json.dumps(r,indent=2))
    print(json.dumps({k:v for k,v in r.items() if k not in ['entries','scalar_checks']},indent=2))
if __name__=='__main__':run()
