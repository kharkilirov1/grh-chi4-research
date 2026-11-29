import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_dh as ae, mpmath as mp
c,N,dps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=ae.assemble(c,N,5,dps); xi=d['xi']
v=[xi[N]]+[mp.sqrt(2)*xi[N+n] for n in range(1,N+1)]
json.dump(dict(c=c,N=N,eps=str(d['eps0']),lam1=str(d['eigenvalues'][1]),v=[str(x) for x in v]),open(f'dhmin_c{c}_N{N}.json','w'))
print('saved',c,N,flush=True)
