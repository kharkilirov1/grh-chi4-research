"""Compare actual prolate arithmetic images, reduced mixtures, and Weil modes."""
from pathlib import Path
import json,sys,re
import mpmath as mp
OUT=Path(__file__).resolve().parent
def evalft(z,w,L):
    def si(x):return mp.sin(x)/x if x else mp.mpf(1)
    omega=2*mp.pi/L
    return w[0]*mp.sqrt(L)*si(z*L/2)+sum(w[n]*(-1)**n*mp.sqrt(L/2)*(si((z+omega*n)*L/2)+si((z-omega*n)*L/2)) for n in range(1,len(w)))
def curvature(w,L):
    omega=2*mp.pi/L
    return L*L/24+mp.sqrt(2)/w[0]*sum(w[n]/(omega*n)**2 for n in range(1,len(w)))
def run():
    rows=[]
    for p in sorted(OUT.glob('q*_c*_N*_K*_p*.json')):
        if not re.fullmatch(r'q\d+_c\d+_N\d+_K\d+_p\d+\.json',p.name):
            continue
        d=json.loads(p.read_text());mp.mp.dps=min(d['dps'],100);q=d['q'];c=d['c'];L=mp.log(c)
        ch=[0,1,0,-1] if q==4 else [0,1,-1]
        def T(z):
            s=mp.mpf('.5')+1j*z
            return (mp.mpf(q)/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,ch)
        tar0=mp.re(T(0));tar2=mp.re(T(2));eta=mp.mpf(q)/(mp.pi*c)
        v=list(map(mp.mpf,d['v']));kv=curvature(v,L)
        record={k:d[k] for k in ['q','c','N','K','dps']}
        profile=[]
        for name,w in [('weil',v),('prolate1',list(map(mp.mpf,d['modes'][0]['w'])))]+[(str(r['modes']),list(map(mp.mpf,r['w']))) for r in d['reduced']]:
            f0=evalft(0,w,L);f2=evalft(2,w,L)
            alpha=-mp.log(mp.re(f0/f2/(tar0/tar2)))/4
            profile.append(dict(name=name,curvature=str(curvature(w,L)),alpha=str(alpha),second_coefficient=str((alpha-eta/16)/eta**2),normalization_at_zero=str(f0)))
        R=mp.mpf(d['modes'][0]['energy_excess_over_gap'])
        bound=mp.sqrt(2*L*R)*mp.power(c,mp.mpf('.25'))
        record.update(profile=profile,c4_energy_ratio=str(R*c**4),c2_distance=str(mp.mpf(d['modes'][0]['distance'])*c*c),strip_halfwidth_half_unnormalized_FT_bound=str(bound))
        rows.append(record)
        print(p.name,'curvature',mp.nstr(kv,8),'c^4 R',mp.nstr(R*c**4,8),'alphas',[(r['name'],mp.nstr(mp.mpf(r['alpha']),8)) for r in profile],flush=True)
    (OUT/'profile_analysis.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':run()
