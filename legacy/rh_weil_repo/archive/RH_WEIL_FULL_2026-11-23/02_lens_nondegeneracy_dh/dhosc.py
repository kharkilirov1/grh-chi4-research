import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import engine_dh as ae, mpmath as mp
lo,hi,tag=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3]
c=lo
while c<=hi+1e-9:
    cc=mp.mpf(round(c,2))
    d=ae.assemble(cc,130,5,50)
    with open(f'dhosc_{tag}.jsonl','a') as f:
        f.write(json.dumps(dict(c=str(cc),e0=str(d['eigenvalues'][0]),e1=str(d['eigenvalues'][1]),e2=str(d['eigenvalues'][2])))+'\n')
    c+=0.1
