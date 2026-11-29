import sys, json, time
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','00_original_package','RH_PRO_PACKAGE','rh_followup','spectral'))
import analytic_engine as ae, mpmath as mp
c,N,dps,q=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
t=time.time(); d=ae.assemble(c,N,q,dps); xi=d['xi']
v=[xi[N]]+[mp.sqrt(2)*xi[N+n] for n in range(1,N+1)]
json.dump(dict(c=c,N=N,dps=dps,eps=str(d['eps0']),lam1=str(d['eigenvalues'][1]),v=[str(x) for x in v]),open(f'q{q}min_c{c}_N{N}.json','w'))
print(c,N,dps,'eps',mp.nstr(d['eps0'],6),'lam1',mp.nstr(d['eigenvalues'][1],6),'sec',round(time.time()-t,1),flush=True)
