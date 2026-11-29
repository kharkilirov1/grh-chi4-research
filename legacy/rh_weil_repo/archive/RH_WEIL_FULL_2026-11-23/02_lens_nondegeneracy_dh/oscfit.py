import json, numpy as np, glob, sys
rows=[]
for p in glob.glob('dhosc_*.jsonl'):
    for l in open(p): rows.append(json.loads(l))
rows.sort(key=lambda r: float(r['c']))
c=np.array([float(r['c']) for r in rows]); cmax=float(sys.argv[1]) if len(sys.argv)>1 else 30.2
CMIN=float(sys.argv[2]) if len(sys.argv)>2 else 0
def fit(key,cmax):
    y=np.array([float(r[key]) for r in rows]); m=(c<=cmax)&(c>=CMIN)&(y>0); cc=c[m]; ly=np.log(y[m]); u=np.log(cc)
    best=None; curve=[]
    for g in np.arange(40,140,0.05):
        bestk=None
        for k in np.arange(0,40,0.5):
            env=np.exp(k*(u-u.mean()))
            X=np.column_stack([np.ones_like(cc),cc,np.log(cc),env*np.cos(g*u),env*np.sin(g*u)])
            coef,res,*_=np.linalg.lstsq(X,ly,rcond=None)
            r=np.sum((X@coef-ly)**2)
            if bestk is None or r<bestk[0]: bestk=(r,k,coef)
        curve.append((g,bestk[0]))
        if best is None or bestk[0]<best[0]: best=(bestk[0],g,bestk[1],bestk[2])
    curve=np.array(curve)
    # trend-only residual for reference
    X0=np.column_stack([np.ones_like(cc),cc,np.log(cc)]); c0,*_=np.linalg.lstsq(X0,ly,rcond=None); r0=np.sum((X0@c0-ly)**2)
    return len(cc),best,curve,r0
for key in ('e0','e1'):
    n,(r,g,k,coef),curve,r0=fit(key,cmax)
    amp_end=0
    # second-best local minimum away from the best (to judge uniqueness)
    far=curve[np.abs(curve[:,0]-g)>5]; g2=far[np.argmin(far[:,1]),0]; r2=far[:,1].min()
    print(f'{key}: n={n} c<= {cmax}: best gamma={g:.2f}  (k={k}) residual={r:.3e}  trend-only residual={r0:.3e}  amplitude at c_max ~{amp_end:.2f}   next-best gamma (|dg|>5)={g2:.2f} residual={r2:.3e}')
    # half-width: range of gamma with residual < 2*min
    ok=curve[curve[:,1]<2*r,0]; print(f'      gamma with residual<2x min: [{ok.min():.2f}, {ok.max():.2f}]')
