import sys, json; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
kind=sys.argv[1]; c=mp.mpf(sys.argv[2]); sigs=[mp.mpf(s) for s in sys.argv[3:]]
eng=__import__('engine_dhs' if kind=='DH' else 'engine_qs'); q=5 if kind=='DH' else 4
for s in sigs:
    d=eng.assemble(c,130,q,50,with_odd=True,sigma=s); mp.mp.dps=20
    e=d['eigenvalues']; o=d['odd_eigenvalues']
    with open(f'sig_{kind}_{int(c)}.jsonl','a') as f: f.write(json.dumps(dict(sigma=str(s),e0=str(e[0]),e1=str(e[1]),o0=str(o[0]),o1=str(o[1])))+'\n')
    print(f'{kind} c={c} sigma={mp.nstr(s,3)}: even0={mp.nstr(e[0],4)} odd0={mp.nstr(o[0],4)} even1={mp.nstr(e[1],3)}',flush=True)
