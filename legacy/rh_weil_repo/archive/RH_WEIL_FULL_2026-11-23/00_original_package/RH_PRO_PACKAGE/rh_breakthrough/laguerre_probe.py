"""Search for violations of F'^2-F*F'' >= 0 in a continuous trial function.

The trial is the even logarithmic arithmetic image of a prolate polynomial
approximation. A negative value rules out an all-real-zero entire function
for that precisely defined finite polynomial trial; the exact PSWF requires
separate control of its Legendre tail.
"""
from pathlib import Path
import sys,json,argparse,time
import mpmath as mp
from prolate_probe import prolate
OUT=Path(__file__).resolve().parent
def evaluator(c,q,coeff):
    lam=mp.sqrt(c);a=mp.log(lam)
    chi=lambda j:((1 if j%4==1 else -1 if j%4==3 else 0) if q==4 else (1 if j%3==1 else -1 if j%3==2 else 0))
    ks=[k for k,v in enumerate(coeff) if v]
    moment={k:mp.mpf(sum(chi(j)*j**k for j in range(1,c+1)))/mp.mpf(c)**k for k in ks}
    terms=[(chi(j),mp.log(lam/j)) for j in range(1,c+1) if chi(j)]
    def values(z):
        s=mp.mpf('.5')+1j*z
        powers=[(ch,logx,mp.exp(s*logx)) for ch,logx in terms]
        A=[sum(ch*logx**r*ex for ch,logx,ex in powers) for r in range(3)]
        B=[(-a)**r*mp.exp(-s*a) for r in range(3)]
        T=[];U=[]
        for r in range(3):
            factor=(-1)**r*mp.factorial(r)
            T.append(factor*sum(coeff[k]/(s+k)**(r+1) for k in ks))
            U.append(factor*sum(coeff[k]*moment[k]/(s+k)**(r+1) for k in ks))
        h=A[0]*T[0]-B[0]*U[0]
        hp=A[1]*T[0]+A[0]*T[1]-B[1]*U[0]-B[0]*U[1]
        hpp=A[2]*T[0]+2*A[1]*T[1]+A[0]*T[2]-B[2]*U[0]-2*B[1]*U[1]-B[0]*U[2]
        return mp.re(h),-mp.im(hp),-mp.re(hpp)
    return values
def run(c,q,K,dps,maximum,step):
    t=time.monotonic();mp.mp.dps=dps
    p=prolate(c,q,K,modes=(1,))[0];f=evaluator(c,q,p['coeff']);f0=f(0)[0]
    negative=[];best=(mp.inf,None)
    for i in range(int(maximum/step)+1):
        z=mp.mpf(i)*mp.mpf(str(step));F,Fp,Fpp=f(z)
        D=(Fp*Fp-F*Fpp)/(f0*f0)
        if D<best[0]:best=(D,z)
        if D<0:negative.append(dict(z=str(z),D=str(D),F=str(F/f0),Fp=str(Fp/f0),Fpp=str(Fpp/f0)))
    rec=dict(c=c,q=q,K=K,dps=dps,maximum=maximum,step=step,negative_count=len(negative),negative=negative,minimum=str(best[0]),at=str(best[1]),prolate_tail=str(p['tail_legendre']),seconds=time.monotonic()-t)
    (OUT/f'laguerre_q{q}_c{c}_K{K}_p{dps}.json').write_text(json.dumps(rec,indent=2))
    print({k:v for k,v in rec.items() if k!='negative'},flush=True)
    if negative:print('first negative',negative[0],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--configs',nargs='*',default=['6:4:36:90','10:4:40:100','14:4:44:110','10:3:44:110']);p.add_argument('--max',type=int,default=160);p.add_argument('--step',type=float,default=.5);a=p.parse_args()
    for s in a.configs:run(*map(int,s.split(':')),a.max,a.step)
