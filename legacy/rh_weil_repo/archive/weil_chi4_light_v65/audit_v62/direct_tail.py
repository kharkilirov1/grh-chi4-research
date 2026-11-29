"""Independent direct tail certificate: exact integer weighted Schur + interval arch bound.
No Rump, no zero ordinates, no finite-window spectral estimates.
The cutoff is adaptive; this does NOT certify the finite prefix or a fork.
Run from any cwd: python audit_v62/direct_tail.py [--verify]
"""
import sys, json, time
from pathlib import Path
from fractions import Fraction
import numpy as np
import mpmath as mp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'cert_engine'))
from iv_bridge import iv_to_scaled_pair
from build_q import get_prime_powers_iv
mp.mp.dps=90; mp.iv.dps=90
NODES=['25.21','27.7','28.0','30.3','32.6','35.0','37.3','39.6','42.0','44.7','47.4','50.1','52.8','55.5','58.2','61.0']
GRID=16000; SCALE=2**28; WSCALE=2**24

def terms_for(c):
    ell=mp.iv.log(mp.iv.mpf(c)); out=[]
    for pk,y,w in get_prime_powers_iv(c):
        if pk>=Fraction(c): continue # a shift by the whole interval is zero a.e.
        sh=GRID*y/ell
        dlo=iv_to_scaled_pair(sh.a,0)[0]; dhi=iv_to_scaled_pair(sh.b,0)[0]
        W=iv_to_scaled_pair(abs(w)*SCALE,0)[1]
        out.append((dlo,dhi,W))
    return out

def apply(w, terms):
    n=len(w); ii=np.arange(n); pad=np.r_[np.zeros(1,dtype=w.dtype),w,np.zeros(1,dtype=w.dtype)]
    out=np.zeros(n,dtype=w.dtype)
    for dlo,dhi,W in terms:
        for ds in (range(-dhi-1,-dlo+1),range(dlo,dhi+2)):
            out+=W*np.maximum.reduce([pad[np.clip(ii+d+1,0,n+1)] for d in ds])
    return out

def schur(c,witness=None):
    terms=terms_for(c)
    if witness is None:
        w=np.ones(GRID)
        for _ in range(200):
            a=apply(w,terms); w=a/a.max()+1e-6
        witness=np.maximum(1,np.rint(w*WSCALE)).astype(np.int64)
    assert len(witness)==GRID and witness.dtype==np.int64 and np.all(witness>0)
    assert 2*sum(W for _,_,W in terms)*int(witness.max()) < 2**63
    exact=apply(witness,terms)
    b=max((int(x)+int(y)-1)//int(y) for x,y in zip(exact,witness))
    assert all(int(x)<=b*int(y) for x,y in zip(exact,witness))
    return b,witness

def lb(c,N,b,sector):
    ell=mp.iv.log(mp.iv.mpf(c)); a=ell/2; pi=mp.iv.pi
    n=N+1; y=n*pi/ell; omega=2*y
    C=mp.iv.exp(-mp.iv.mpf('1.5')*ell)/(1-mp.iv.exp(-2*ell))
    d=mp.iv.log(4/pi)+mp.iv.log(y)-(mp.iv.mpf('0.5')+pi/4)/y-(1/y**2+pi/(2*y))/(4*a)-C/(a*omega**2)
    e=1/(2*y)+C/omega
    # Hankel baseline is +/- H/2; error <=4e. Extra diagonal term
    # retained conservatively (not needed if diagonal included in Hankel).
    return d-(pi/2 if sector=='odd' else 0)-4*e-(pi/4+e)/(pi*n)-mp.iv.mpf(b)/SCALE

def floor6(x):
    return iv_to_scaled_pair(x*10**6,0)[0]

def cutoff(c,b,sector):
    lo,hi=0,300
    while floor6(lb(c,hi,b,sector))<10**6: hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if floor6(lb(c,mid,b,sector))>=10**6: hi=mid
        else: lo=mid
    return hi

def main():
    verify='--verify' in sys.argv
    old=np.load(HERE/'tail_weights.npz',allow_pickle=False) if verify else None
    weights={}; results=[]
    for i,c in enumerate(NODES):
        b,w=schur(c,old[f'w{i}'] if verify else None); weights[f'w{i}']=w
        for sector in ('odd','even'):
            N=cutoff(c,b,sector)
            row=dict(c=c,sector=sector,N_mid=N,B_w_num=b,B_w_den=SCALE,mu_num=floor6(lb(c,N,b,sector)),mu_den=10**6,mu_at_N300_num=floor6(lb(c,300,b,sector)),status='DIRECT_TAIL_PASS')
            assert row['mu_num']>=10**6; results.append(row)
            print(c,sector,'N=',N,'B_w=',b/SCALE,'mu_at_300=',row['mu_at_N300_num']/10**6,'mu=',row['mu_num']/10**6,flush=True)
    obj={'method':'integer-weight Schur; elementary digamma enclosure; discrete Hilbert/Hankel inequality','cutoff_convention':'n>N_mid','grid':GRID,'witness_scale':WSCALE,'results':results,'warning':'Tail only; no full spectrum or monotone fork certificate.'}
    if verify:
        assert obj==json.loads((HERE/'tail_mu_direct.json').read_text())
        print('VERIFIED all 32 direct tail certificates')
    else:
        np.savez_compressed(HERE/'tail_weights.npz',**weights)
        (HERE/'tail_mu_direct.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__': main()
