"""Generalized Laguerre necessary conditions for real-zero trial transforms."""
from pathlib import Path
import argparse,json,math,time
import mpmath as mp
from prolate_probe import prolate
OUT=Path(__file__).resolve().parent
def run(c,q,K,dps,order):
    start=time.monotonic();mp.mp.dps=dps
    p=prolate(c,q,K,(1,))[0];coeff=p['coeff'];lam=mp.sqrt(c);a=mp.log(lam)
    chi=lambda j:((1 if j%4==1 else -1 if j%4==3 else 0) if q==4 else (1 if j%3==1 else -1 if j%3==2 else 0))
    ks=[k for k,v in enumerate(coeff) if v]
    mom={k:mp.mpf(sum(chi(j)*j**k for j in range(1,c+1)))/mp.mpf(c)**k for k in ks}
    terms=[(chi(j),mp.log(lam/j)) for j in range(1,c+1) if chi(j)]
    def derivs(z):
        s=mp.mpf('.5')+1j*z;maxr=2*order
        ae=[(ch,r,mp.exp(s*r)) for ch,r in terms]
        A=[sum(ch*r**j*ex for ch,r,ex in ae) for j in range(maxr+1)]
        B=[(-a)**r*mp.exp(-a*s) for r in range(maxr+1)]
        T=[];U=[]
        for r in range(maxr+1):
            f=(-1)**r*math.factorial(r)
            T.append(f*sum(coeff[k]/(s+k)**(r+1) for k in ks))
            U.append(f*sum(coeff[k]*mom[k]/(s+k)**(r+1) for k in ks))
        return [mp.re(1j**r*sum(math.comb(r,j)*(A[j]*T[r-j]-B[j]*U[r-j]) for j in range(r+1))) for r in range(maxr+1)]
    grid=list(range(0,162,2))+list(range(200,3001,100));neg=[];mins=[(mp.inf,None)]*order
    for z in grid:
        D=derivs(z)
        for n in range(1,order+1):
            ts=[(-1)**(j+n)*math.comb(2*n,j)*D[j]*D[2*n-j] for j in range(2*n+1)]
            denom=sum(abs(t) for t in ts);ratio=sum(ts)/denom if denom else 0
            if ratio<mins[n-1][0]:mins[n-1]=(ratio,z)
            if ratio<-mp.mpf('1e-45'):neg.append(dict(order=n,z=z,relative=str(ratio),L=str(sum(ts)/math.factorial(2*n))))
    rec=dict(c=c,q=q,K=K,dps=dps,order=order,grid=grid,negative=neg,minima=[dict(order=n+1,relative=str(x),z=z) for n,(x,z) in enumerate(mins)],seconds=time.monotonic()-start)
    (OUT/f'generalized_laguerre_q{q}_c{c}_K{K}.json').write_text(json.dumps(rec,indent=2))
    print('q',q,'c',c,'negative',len(neg),'first',neg[:3],'minima',rec['minima'],'seconds',rec['seconds'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--configs',nargs='*',default=['14:4:44:110','40:4:80:150','21:3:60:130']);p.add_argument('--order',type=int,default=8);a=p.parse_args()
    for s in a.configs:run(*map(int,s.split(':')),a.order)
