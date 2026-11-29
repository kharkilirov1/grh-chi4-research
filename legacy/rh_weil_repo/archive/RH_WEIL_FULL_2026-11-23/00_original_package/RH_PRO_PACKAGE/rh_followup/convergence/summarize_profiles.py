"""Summarize stored runs; do not recompute any matrix eigenproblem."""
from pathlib import Path
import sys,json
import mpmath as mp
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT));import rh_corrected_engine as ce
OUT=Path(__file__).resolve().parent
def parse(s):
    z=complex(s);return mp.mpc(str(z.real),str(z.imag))
def run():
    rows=[]
    for path in sorted(OUT.glob('q*_c*_N*_p*.json')):
        d=json.loads(path.read_text());mp.mp.dps=d['dps'];q=d['q'];c=d['c'];N=d['N'];L=mp.log(c)
        eta=mp.mpf(q)/(mp.pi*c)
        maxima=[mp.mpf(0)]*3
        for zs,record in d['values'].items():
            z=parse(zs);f=mp.mpc(*record['F']);target=mp.mpc(*record['Lambda'])
            terms=[eta*(z*z-4)/16,eta**2*7*(z*z-4)/256,eta**3*(151*(z*z-4)/6144+(z**4-16)/3072)]
            for order in range(1,4):maxima[order-1]=max(maxima[order-1],abs(f*mp.exp(-sum(terms[:order]))-target))
        data=dict(xi=list(map(mp.mpf,d['xi'])),poles=[2*mp.pi*n/L for n in range(-N,N+1)],L=L)
        FT=lambda z:mp.re(ce.centered_transform(z,data)/mp.sqrt(L))
        ch=[0,1,0,-1] if q==4 else [0,1,-1]
        def target(z):
            s=mp.mpf('.5')+1j*z
            return (mp.mpf(q)/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,ch)
        guess=('5.9','6.1') if q==4 else ('8','8.1')
        gamma=mp.findroot(lambda z:mp.re(target(z)),tuple(map(mp.mpf,guess)))
        g=lambda z:sum(x/(z-p) for x,p in zip(data['xi'],data['poles']))
        root=mp.findroot(g,(gamma-mp.mpf('.001'),gamma+mp.mpf('.001')))
        D=abs(mp.diff(FT,gamma));B=L**mp.mpf('2.5')/mp.sqrt(80)
        A=abs(mp.mpf(d['eps']))*mp.mpf(d['dual_norm'])
        radius=3*A/D;m=D-B*radius
        row={k:d[k] for k in ['q','c','N','dps','eps','alpha_ratio','max_raw','max_fitted','dual_norm']}
        row.update(formal_errors=[str(x) for x in maxima],root_error=str(abs(root-gamma)),root_ratio=str(abs(root-gamma)/mp.mpf(d['eps'])),FT_derivative=str(D),FT_second_derivative_global_bound=str(B),lemma_radius=str(radius),lemma_derivative_lower_bound=str(m),lemma_root_bound=str(A/m),lemma_conditions_numerically_satisfied=bool(m>0 and A<m*radius))
        rows.append(row)
    (OUT/'profile_summary.json').write_text(json.dumps(rows,indent=2))
    for d in rows:
        print('q',d['q'],'c',d['c'],'N',d['N'],'err1/2/3',*[mp.nstr(mp.mpf(x),7) for x in d['formal_errors']],'root err/bound',mp.nstr(mp.mpf(d['root_error']),7),mp.nstr(mp.mpf(d['lemma_root_bound']),7),'alpha ratio',mp.nstr(mp.mpf(d['alpha_ratio']),8))
if __name__=='__main__':run()
