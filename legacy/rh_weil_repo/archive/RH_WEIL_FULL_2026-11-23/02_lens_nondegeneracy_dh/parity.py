import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_q as ae, mpmath as mp
for c,N,dps,q in [(20,86,66,4),(28,123,80,4),(33,140,88,4),(20,86,66,5),(33,140,88,5)]:
    d=ae.assemble(c,N,q,dps,with_odd=True)
    e=d['eps0']; o=d['odd_eigenvalues'][0]
    print(f'q={q} c={c}: lambda0_even={mp.nstr(e,5)}  lambda0_odd={mp.nstr(o,5)}  odd/even={mp.nstr(o/e,4)}',flush=True)
