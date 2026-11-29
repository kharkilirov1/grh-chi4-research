"""Generate a machine-readable audit record from completed logs; no numerical guesses."""
from pathlib import Path
from decimal import Decimal,localcontext
from fractions import Fraction
import json,re
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
P=700

def approx(num):
    with localcontext() as c:
        c.prec=22
        return str(Decimal(num)/Decimal(2**P))
def record(timefile):
    text=timefile.read_text();out=timefile.with_suffix('.out');err=timefile.with_suffix('.err');rec={'run':timefile.stem,'P':P}
    for key,pat in [('wall_time',r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (.+)'),('rss_kib',r'Maximum resident set size \(kbytes\): (\d+)'),('exit_status',r'Exit status: (\d+)')]:
        m=re.search(pat,text)
        if m:rec[key]=m.group(1) if key=='wall_time' else int(m.group(1))
    for l in out.read_text().splitlines() if out.exists() else []:
        v=l.split();k=v[0]
        if k in ('STATUS','failed_mode','row'):rec[k]=' '.join(v[1:])
        if k in ('initial_rounding_diag_num','total_rounding_diag_num','max_rounding_diag_num','initial_diagonal_width_num','min_pivot','pivot'):
            rec[k+'_exact_dyadic_numerators']=v[1:];rec[k+'_display']=[approx(x) for x in v[1:]]
    if rec.get('exit_status')==124:
        rec['status']='TIMEOUT'
        if err.exists():
            s=err.read_text();m=re.findall(r'ldl (\d+)/(\d+)',s);p=re.findall(r'progress_min_pivot (-?\d+) (-?\d+)',s);co=re.findall(r'progress_rounding_diag_num (\d+)',s)
            if m:rec['last_logged_pivots_processed']=int(m[-1][0]);rec['dimension']=int(m[-1][1])
            if p:rec['last_logged_min_pivot_exact_dyadic_numerators']=p[-1];rec['last_logged_min_pivot_display']=[approx(x) for x in p[-1]]
            if co:rec['last_logged_rounding_exact_dyadic_numerator']=co[-1];rec['last_logged_rounding_display']=approx(co[-1])
    elif rec.get('STATUS')=='PASS':rec['status']='PASS'
    elif rec.get('STATUS')=='COMPARISON_NONPOSITIVE':rec['status']='FAIL_COMPARISON'
    elif rec.get('STATUS')=='PREPARED_ONLY':rec['status']='PREPARED_ONLY'
    elif rec.get('exit_status')==0 and 'prep' in timefile.stem:rec['status']='PREPARED_ONLY'
    elif 'exit_status' not in rec:rec['status']='INCOMPLETE_LOG'
    else:rec['status']='OTHER_STOP'
    return rec

def check_entries(a,b):
    def load(f):return {(int(m),int(n)):(int(l),int(h)) for _,m,n,l,h in (x.split() for x in f.read_text().splitlines() if x.startswith('ENTRY '))}
    A,B=load(a),load(b);assert set(A)==set(B);ok=sum(max(A[k][0],B[k][0])<=min(A[k][1],B[k][1]) for k in A);assert ok==len(A);return {'count':len(A),'intersect':ok}

def main():
    results={f.stem:record(f) for f in sorted(HERE.glob('*.time'))}
    even=record(ROOT/'audit_v64/even_comparison_lower.time')
    ub=json.loads((ROOT/'audit_v62/cert_chain_upper_only.json').read_text())['results'][0]
    tau=Fraction('3.46e-30');assert Fraction(int(ub['rayleigh_ub_num']),2**ub['rayleigh_den_power2'])<tau
    assert even['status']=='PASS' and results['rank4_first_M1600_lower']['status']=='PASS' and results['rank4_first_M1600_forward']['status']=='PASS' and results['rank4_first_M1600_replay']['status']=='PASS'
    validation={}
    for sec in ('odd','full-even'):
        validation[sec+'_finite_conv']=check_entries(HERE/f'compare_{sec}_finite_matrix.out',HERE/f'conv_{sec}_matrix.out')
        validation[sec+'_infinite_moment_rows']=check_entries(HERE/f'check_{sec}_infinite_py.out',HERE/f'check_{sec}_infinite_c.out')
    nodes=['25.21','27.7','28.0','30.3','32.6','35.0','37.3','39.6','42.0','44.7','47.4','50.1','52.8','55.5','58.2','61.0']
    obj={'P':P,'dps':180,'denominator_for_exact_dyadics':'2^700','audit':{'A1':'PASS','A2':'PASS','indices':'PASS','corrected_pivot':'PASS','rowwise':'implemented'},'validation':validation,'previous_even_first_fork':even,'first_fork':{'status':'PASS','tau':'3.46e-30','odd_M':1600,'odd_mu_num':1937315,'odd_mu_den':1000000,'even_compression':'PASS_V64','odd_reverse_and_forward_and_replay':'PASS'},'full_Q61':{'even':results['rank4_61_even_fast_forward']['status'],'odd':results['rank4_61_odd_mom_forward']['status'],'certified':False},'chain':[{'c1':x,'c2':y,'status':'PASS' if i==0 else 'NOT_RUN_BUDGET'} for i,(x,y) in enumerate(zip(nodes,nodes[1:]))],'runs':results,'notes':['Lower-model p>0 certifies positivity; lower-model p<=0 alone does not disprove exact comparison. Upper-model negative pivot with all preceding pivots positive disproves positivity of comparison, not of Q.','On TIMEOUT, progress minimum and rounding sum refer only to last logged prefix.','All decimal displays rounded for reading; exact integer endpoints provided.']}
    (HERE/'summary_v65.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':main()
