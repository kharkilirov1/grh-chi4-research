"""Checkpointed driver for strict shifted residual-Schur forks.
Runs only after the first fork passes both sectors, unless --force is given.
Unattempted nodes are never counted as certificates. Existing results preserved.
Budget guard prevents huge dense GMP allocations; NOT_RUN_BUDGET != FAIL.
"""
import argparse, json, time, math
from pathlib import Path
from residual_schur import run
from direct_tail import NODES
HERE=Path(__file__).resolve().parent

def existing(c,sector):
    rows=[]
    for f in HERE.glob(f'residual_{c}_{sector}_K*.json'):
        x=json.loads(f.read_text());x['result_file']=f.name;rows.append(x)
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',action='store_true');p.add_argument('--force',action='store_true');p.add_argument('--cap',type=int,default=1000);p.add_argument('--sector-timeout',type=int,default=150);p.add_argument('--wall-budget',type=int,default=600);args=p.parse_args()
    started=time.monotonic(); tail=json.loads((HERE/'tail_mu_direct.json').read_text())['results']; ub=json.loads((HERE/'cert_chain_upper_only.json').read_text())['results']
    out=[]
    first_closed=all(any(x.get('status')=='PASS' for x in existing(NODES[1],s)) for s in ('even','odd'))
    for j in range(1,len(NODES)):
        c=NODES[j];row={'from':NODES[j-1],'to':c,'sectors':{}}
        for sec in ('even','odd'):
            prior=existing(c,sec);passes=[x for x in prior if x.get('status')=='PASS']; tc=next(r for r in tail if r['c']==c and r['sector']==sec)
            if passes: x=passes[-1];st='PASS'
            elif args.run and (first_closed or args.force or j==1) and time.monotonic()-started<args.wall_budget:
                n=tc['N_mid']; k=512 if sec=='even' else 256
                if n>args.cap:x={'status':'NOT_RUN_BUDGET','reason':f'N={n} exceeds cap={args.cap}'}
                else:
                    # Conservative truncation order based on target exponent;
                    # actual analytic remainder checked by the verifier.
                    order=max(36,math.ceil((-math.log10(float(ub[j-1]['rayleigh_ub_display']))+16)*math.log(10)/(4*math.log(2))))
                    try:x=run(c,sec,k,args.sector_timeout,KT=order,cap=args.cap,moments=True)
                    except Exception as e:x={'status':'ERROR','error':repr(e)}
                st=x['status']
            elif prior:
                x=prior[-1];st='FAIL' if any(r.get('status')=='FAIL' for r in prior) else x['status']
            else:
                st='NOT_RUN_BUDGET' if tc['N_mid']>args.cap else 'NOT_RUN_DEPENDENCY' if not first_closed else 'NOT_RUN_TIME_BUDGET' if args.run else 'NOT_RUN';x={'status':st}
            row['sectors'][sec]={'status':st,'N_cert':tc['N_mid'],'mu_num':tc['mu_num'],'mu_den':tc['mu_den'],'attempts':[{'file':r['result_file'],'status':r['status']} for r in prior]}
            if x.get('result_file'):row['sectors'][sec]['selected']=x['result_file']
        ss=[v['status'] for v in row['sectors'].values()];row['status']='PASS' if all(s=='PASS' for s in ss) else 'FAIL' if 'FAIL' in ss else 'TIMEOUT' if 'TIMEOUT' in ss else 'NOT_RUN'
        if j==1:first_closed=row['status']=='PASS'
        out.append(row)
        (HERE/'residual_chain_status.json').write_text(json.dumps({'first_fork_closed':first_closed,'fully_closed':sum(x['status']=='PASS' for x in out),'expected_forks':15,'rows':out},indent=2)+'\n')
        print(row['from'],c,row['status'],ss,flush=True)
if __name__=='__main__':main()
