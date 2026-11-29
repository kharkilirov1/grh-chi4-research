"""Finite-support residual Schur. Input to residual_iv: N K Z R P sector,
2/pi,sqrt(2)/pi,tau,mu,rho,S[0:Z+1],D[0:N+K+1],X[K,d],U[d+K,R].
All numbers except header are fixed-point interval pairs. X exact dyadic.
U U^T + rho I bounds coupling Gram above Z on extended support.
C+GMP computes finite residual, congruence and reverse Cholesky.
"""
import argparse,sys,json,time,subprocess,gzip,shutil
from pathlib import Path
import numpy as np
import scipy.linalg as la
import mpmath as mp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'cert_engine'))
import build_q as b
from iv_bridge import iv_to_scaled_pair
from direct_tail import NODES

def midpoint(x): return float(x.mid)
def run(c,sec,K,timeout,P=700,dps=180,KT=64,cap=1000,moments=False):
    t0=time.monotonic(); mp.mp.dps=mp.iv.dps=dps; iv=mp.iv; pi=iv.pi
    tail=json.loads((HERE/'tail_mu_direct.json').read_text())['results']; ub=json.loads((HERE/'cert_chain_upper_only.json').read_text())['results']
    odd=sec in ('odd','odd-zero'); tc=next(x for x in tail if x['c']==c and x['sector']==('odd' if odd else 'even')); N=tc['N_mid']; M=N+K; Z=2*M; first=0 if sec=='full-even' else 1; dim=N-first+1
    mu=iv.mpf(tc['mu_num'])/tc['mu_den']; ix=NODES.index(c)
    if sec in ('full-even','odd-zero'): tau=iv.mpf(0)
    elif c=='27.7': tau=iv.mpf('3.46e-30')
    elif ix>0:
        u=ub[ix-1]; tau=iv.mpf(int(u['rayleigh_ub_num']))/2**u['rayleigh_den_power2']*iv.mpf('1.002')
    else: raise ValueError('no previous node')
    row=dict(c=c,sector=sec,N=N,K=K,Z=Z,KT=KT,P=P,dps=dps,mu_num=tc['mu_num'],mu_den=tc['mu_den'],tau=str(tau),far_model="correlated" if moments else "diagonal_CS",X_shape=[K,dim])
    if N>cap:
        row.update(status='NOT_RUN_BUDGET',reason=f'dense prefix {N} exceeds configured cap {cap}'); return row
    if sec not in ('full-even','odd-zero'):
        u=ub[ix-1]; assert tau.a>iv.mpf(int(u['rayleigh_ub_num']))/2**u['rayleigh_den_power2']
    code=0 if odd else (2 if first==0 else 1)
    print(c,sec,'precompute',N,K,Z,flush=True)
    S,D=b.precompute_SD_iv(c,Z,M,65)
    s=np.array([midpoint(x) for x in S]); ds=np.array([midpoint(x) for x in D]); nn=np.arange(N+1,M+1)[:,None]; mm=np.arange(first,M+1)[None,:]; den=nn**2-mm**2; den[den==0]=1
    mat=-2*(-1.)**(nn-mm)*(nn*s[mm]-mm*s[nn] if odd else mm*s[mm]-nn*s[nn])/(np.pi*den)
    if first==0: mat[:,0]=-(-1.)**nn[:,0]*np.sqrt(2)*s[nn[:,0]]/(np.pi*nn[:,0])
    mat[np.arange(K),dim+np.arange(K)]=ds[nn[:,0]]+(-1 if odd else 1)*s[nn[:,0]]/(np.pi*nn[:,0])-midpoint(tau)
    X=la.solve(mat[:,dim:],mat[:,:dim],assume_a='pos'); assert np.all(np.isfinite(X))
    # Taylor coefficients c_k=(Z/n)^(2k)/n and c_{KT+k}=(Z/n)^(2k+1)/n.
    # S_n multiplies group 2 for odd, group 1 for even.
    if moments:
        from residual_moments import far_factor
        U,rho=far_factor(c,sec,M,Z,KT,S,first,P)
    else:
        Sup=b.sup_S_tail_bound_iv(c,Z); rr=iv.mpf(M)/Z; eta=iv.mpf('0.01')
        weights=[rr**(2*k) for k in range(KT)]+[rr**(2*k+1) for k in range(KT)]
        sw=sum(weights); scales=[]
        for group in range(2):
            for k in range(KT):
                power=4*k+2+2*group; bound=iv.mpf(1)/((power-1)*Z)
                if (odd and group==1) or (not odd and group==0): bound*=Sup**2
                scales.append(iv.sqrt((1+eta)*sw*bound/weights[group*KT+k]))
        U=[]
        for m in range(first,M+1):
            sg=(-1)**m; mr=iv.mpf(m)/Z; powr=iv.mpf(1); v1=[];v2=[]
            for k in range(KT):
                if m==0: a=-iv.sqrt(2)/pi if k==0 else iv.mpf(0); z=iv.mpf(0)
                elif odd: a=-2*sg/pi*powr*S[m]; z=2*sg/pi*powr*mr
                else: a=2*sg/pi*powr;z=-2*sg/pi*powr*mr*S[m]
                v1.append(a*scales[k]);v2.append(z*scales[KT+k]);powr*=mr**2
            U.append(v1+v2)
        rho=iv.mpf(0)
        for m in range(max(1,first),M+1):
            r=iv.mpf(m)/Z; v=abs(S[m])+r*Sup if odd else r*abs(S[m])+Sup
            rho+=(2/pi)**2*r**(4*KT)*v**2/(1-r**2)**2/((4*KT+1)*Z)
        rho*=1+1/eta
    # Optimize witness for the actual sufficient quadratic comparison matrix,
    # including finite far coupling and the analytic far Gram model.
    nfar=np.arange(M+1,Z+1)[:,None]; mfull=np.arange(first,M+1)[None,:]
    far=-2*(-1.)**(nfar-mfull)*(nfar*s[mfull]-mfull*s[nfar] if odd else mfull*s[mfull]-nfar*s[nfar])/(np.pi*(nfar*nfar-mfull*mfull))
    if first==0: far[:,0]=-(-1.)**nfar[:,0]*np.sqrt(2)*s[nfar[:,0]]/(np.pi*nfar[:,0])
    Uf=np.array([[midpoint(v) for v in us] for us in U]); F=np.vstack([far,Uf.T]); Fb,Fc=F[:,:dim],F[:,dim:]; C=mat[:,dim:]; Bstar=mat[:,:dim]; gap=midpoint(mu-tau)
    H=C@C+Fc.T@Fc-gap*C; H=(H+H.T)/2
    try: Xopt=la.solve(H,(C-gap*np.eye(K))@Bstar+Fc.T@Fb,assume_a='pos'); X=Xopt
    except la.LinAlgError: pass
    prefix=HERE/f'residual_{c}_{sec}_K{K}_{"corr" if moments else "opt"}'; path=Path(str(prefix)+'.input')
    def put(f,seq): f.write(' '.join(f'{l} {h}' for l,h in (iv_to_scaled_pair(z,P) for z in seq))+'\n')
    with path.open('w') as f:
        f.write(f'{N} {K} {Z} {len(U[0])} {P} {code}\n');put(f,[2/pi,iv.sqrt(2)/pi,tau,mu,rho]);put(f,S);put(f,D)
        for xs in X:
            vals=[iv.mpf(float(x)) for x in xs];assert all(l==h for l,h in (iv_to_scaled_pair(v,P) for v in vals));put(f,vals)
        for us in U:put(f,us)
    print(c,sec,'GMP start',flush=True)
    try:
        with open(str(prefix)+'.stderr','w') as err:
            proc=subprocess.run([str(HERE.parent/'cert_engine'/'residual_iv'),str(path)],stdout=subprocess.PIPE,stderr=err,text=True,timeout=timeout)
        out=proc.stdout; row['returncode']=proc.returncode
    except subprocess.TimeoutExpired as e:
        out=e.stdout or '';out=out.decode() if isinstance(out,bytes) else out; row['status']='TIMEOUT'
    Path(str(prefix)+'.stdout').write_text(out)
    for line in out.splitlines():
        tok=line.split()
        if tok[0]=='STATUS':row['status']=tok[1]
        elif tok[0]=='row':row['failed_reverse_row']=int(tok[1])
        elif len(tok)==3:
            lo,hi=map(int,tok[1:]);row[tok[0]]={'lo_num':str(lo),'hi_num':str(hi),'den_power2':P,'lo_display':mp.nstr(mp.mpf(lo)/2**P,18),'hi_display':mp.nstr(mp.mpf(hi)/2**P,18)}
    row.setdefault('status','ERROR');row['runtime_sec']=round(time.monotonic()-t0,3)
    with path.open('rb') as f,gzip.open(str(path)+'.gz','wb',compresslevel=3) as g:shutil.copyfileobj(f,g)
    path.unlink()
    Path(str(prefix)+'.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True);return row

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--c',default='27.7');p.add_argument('--sector',choices=['odd','even','full-even','odd-zero'],required=True);p.add_argument('--K',type=int,default=32);p.add_argument('--timeout',type=int,default=180);p.add_argument('--cap',type=int,default=1000);p.add_argument('--moments',action='store_true');p.add_argument('--KT',type=int,default=64);args=p.parse_args();print(run(args.c,args.sector,args.K,args.timeout,cap=args.cap,moments=args.moments,KT=args.KT),flush=True)
