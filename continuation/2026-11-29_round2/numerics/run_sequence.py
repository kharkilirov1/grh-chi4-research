#!/usr/bin/env python3
"""Separate fresh process per level; writes only this round's directory."""
import sys
sys.dont_write_bytecode=True
import argparse,json,os,subprocess,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser();p.add_argument('--family',choices=['dyadic','ratio3'],required=True)
    p.add_argument('--max-k',type=int,required=True);p.add_argument('--min-k',type=int,default=0)
    a=p.parse_args();logs=HERE/'logs';logs.mkdir(exist_ok=True)
    env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1'
    for k in range(a.min_k,a.max_k+1):
        started=time.monotonic();path=logs/f'{a.family}_k{k:02d}.log'
        if path.exists():raise RuntimeError('Refusing to overwrite existing run log')
        with path.open('w') as log:
            r=subprocess.run([sys.executable,'-B','-X','faulthandler',str(HERE/'round2_solver.py'),
                              '--family',a.family,'--k',str(k)],env=env,stdout=log,stderr=subprocess.STDOUT)
        print(json.dumps({'family':a.family,'k':k,'exit_code':r.returncode,'seconds':time.monotonic()-started}),flush=True)
        if r.returncode:raise SystemExit(r.returncode)
if __name__=='__main__':main()
