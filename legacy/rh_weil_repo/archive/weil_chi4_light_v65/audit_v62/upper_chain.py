"""Rayleigh upper bounds for the even ground state on all 16 nodes.
Requires cert_engine/iv (make -C cert_engine). No tail assumption.
Exact serialized upper endpoints are dyadic rational enclosures.
"""
import sys,json,math,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'cert_engine'))
from build_q import precompute_SD_iv, build_even_matrix_iv
from iv_bridge import run_iv_engine,iv_to_scaled_pair
from direct_tail import NODES

def job(c):
    t=time.time(); mp.mp.dps=180;mp.iv.dps=180;N=max(80,math.ceil(3*float(c)));P=700;J=65
    try:
        S,D=precompute_SD_iv(c,N,N,J);A=build_even_matrix_iv(S,D,N)
        r=run_iv_engine(A,P,mode=5,scratch_dir=str(HERE))
        lo,hi=iv_to_scaled_pair(r['rayleigh'],P)
        rec={'c':c,'N_ev':N,'dps':180,'P':P,'J_terms':J,'rayleigh_lo_num':str(lo),'rayleigh_ub_num':str(hi),'rayleigh_den_power2':P,'rayleigh_ub_display':mp.nstr(mp.mpf(hi)*mp.power(2,-P),17),'status':'RAYLEIGH_UB_PASS','runtime_sec':round(time.time()-t,3)}
    except Exception as e: rec={'c':c,'status':'FAIL','error':str(e)}
    print(c,rec['status'],rec.get('rayleigh_ub_display'),flush=True)
    return rec
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as ex:
        rows=list(ex.map(job,NODES))
    (HERE/'cert_chain_upper_only.json').write_text(json.dumps({'warning':'Only full-form Rayleigh UBs. No lower bounds or forks certified. Display strings not directed rounding; use exact dyadic endpoints.', 'results':rows},indent=2)+'\n')
