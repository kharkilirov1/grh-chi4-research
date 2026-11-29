"""Check finite secular numerators for nonreal squared roots.

This is an adversarial numerical check, not a proof that every zero is real.
"""
from pathlib import Path
import argparse,json
import mpmath as mp
OUT=Path(__file__).resolve().parent
def run(filename):
    data=json.loads((OUT/filename).read_text());mp.mp.dps=90
    L=mp.log(data['c']);N=data['N'];ps=[(2*mp.pi*n/L)**2 for n in range(1,N+1)]
    rows=[]
    for name,ww in [('weil',data['v']),('prolate1',data['modes'][0]['w']),('reduced3',data['reduced'][-1]['w'])]:
        w=list(map(mp.mpf,ww));S=w[0]+mp.sqrt(2)*sum(w[1:]);A=mp.matrix(N)
        for i in range(N):
            u=mp.sqrt(2)*w[i+1]*ps[i]/S
            for j in range(N):A[i,j]=(ps[i] if i==j else 0)-u
        E=mp.eig(A,left=False,right=False)
        bad=[x for x in E if abs(mp.im(x))>mp.mpf('1e-40') or mp.re(x)<0]
        row=dict(name=name,nonreal_or_negative_squared_roots=len(bad),max_imag=str(max(abs(mp.im(x)) for x in E)),bad=[[str(mp.re(x)),str(mp.im(x))] for x in bad],endpoint_sum=str(S))
        rows.append(row);print(filename,row,flush=True)
    (OUT/(filename.removesuffix('.json')+'_roots.json')).write_text(json.dumps(rows,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('files',nargs='*',default=['q4_c10_N40_K40_p110.json','q4_c14_N40_K56_p140.json']);a=p.parse_args()
    for f in a.files:run(f)
