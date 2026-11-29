import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_dh as ae, mpmath as mp
out=[]
for c in [mp.mpf(x) for x in sys.argv[1:]]:
    N=int(1.1*float(c)*float(mp.log(c)))+30
    d=ae.assemble(c,N,5,66,with_odd=True); mp.mp.dps=30
    e=[d['eigenvalues'][j] for j in range(4)]; o=[d['odd_eigenvalues'][j] for j in range(4)]
    out.append(dict(c=str(c),N=N,even=[str(x) for x in e],odd=[str(x) for x in o]))
    json.dump(out,open('dhfine_'+sys.argv[1]+'.json','w'))
    print(f'c={mp.nstr(c,5)}: E={[mp.nstr(x,3) for x in e]} O={[mp.nstr(x,3) for x in o]}',flush=True)
