import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_dh as ae, mpmath as mp
for c in [mp.mpf(x) for x in sys.argv[1:]]:
    N=int(1.1*float(c)*float(mp.log(c)))+30
    d=ae.assemble(c,N,5,64,with_odd=True); mp.mp.dps=30
    e=d['eigenvalues']; o=d['odd_eigenvalues']
    print(f'c={mp.nstr(c,5)} N={N}: even0={mp.nstr(e[0],4)} even1={mp.nstr(e[1],4)} odd0={mp.nstr(o[0],4)} odd1={mp.nstr(o[1],4)}  2T={mp.nstr(4*mp.pi*c/5,5)}',flush=True)
