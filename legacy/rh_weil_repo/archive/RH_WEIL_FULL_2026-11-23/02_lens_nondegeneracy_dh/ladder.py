import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_q as ae, mpmath as mp, json
c,N,dps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=ae.assemble(c,N,4,dps); E=d['eigenvalues']
json.dump(dict(c=c,N=N,E=[str(E[j]) for j in range(6)]),open(f'ladder_c{c}_N{N}.json','w'))
print(c,N,' '.join(mp.nstr(E[j],6) for j in range(5)),flush=True)
