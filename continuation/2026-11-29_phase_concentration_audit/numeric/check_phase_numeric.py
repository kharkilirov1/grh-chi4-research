"""Independent finite diagnostics; no infinite or phasewise bound is certified."""
from pathlib import Path
from fractions import Fraction
import argparse, hashlib, json, math
import numpy as np
from scipy.special import sici

HERE=Path(__file__).resolve().parent
EXPECTED={100:(0.004591303451370676,0.28377682853753283),1000:(0.00604964391422457,0.35362030569051395),22027:(0.006616019202707166,0.4039970803867272),65536:(0.006628320007189915,0.4153484038347247)}

def sieve(D):
    mu=np.ones(D+1,dtype=np.int8);mu[0]=0
    prime=np.ones(D+1,dtype=bool);prime[:2]=False
    jordan=np.arange(D+1,dtype=np.int64)**2
    for p in range(2,D+1):
        if prime[p]:
            prime[p*p::p]=False
            mu[p::p]*=-1
            mu[p*p::p*p]=0
            jordan[p::p]=(jordan[p::p]//(p*p))*(p*p-1)
    return mu,jordan

def coefficients(D):
    mu,jordan=sieve(D);n=np.arange(1,D+1)
    w=mu[1:].astype(float)*(1-np.log(n)/math.log(D));w[n%2==0]=0
    chi=np.where(n%4==1,1,np.where(n%4==3,-1,0))
    return n,w,w*chi/n,jordan

def cell_zero(D):
    n,w,c,jordan=coefficients(D)
    delta=math.sqrt(math.log(math.log(D)))/math.log(D)**2
    nonzero=n[c!=0];counts=(np.floor(delta*nonzero).astype(np.int64)+1)//2
    count=int(counts.sum());times=np.empty(count);jumps=np.empty(count);pos=0
    for d,number in zip(nonzero,counts):
        if not number:continue
        k=np.arange(1,2*number,2)
        times[pos:pos+number]=k/d
        jumps[pos:pos+number]=c[d-1]*np.where(k%4==1,1,-1)
        pos+=number
    assert pos==count and times.min()>=1/D-1e-15 and times.max()<=delta
    order=np.argsort(times,kind='stable');times=times[order];jumps=jumps[order]
    values=np.cumsum(jumps);right=np.r_[times[1:],delta]
    energy=float(np.sum(values**2*(right-times)/(times*right)))
    return energy,count,delta

def rational_cells(D,period=False):
    n,w,c,jordan=coefficients(D);ns=n[c!=0];co=c[c!=0]
    right=4.0 if period else math.sqrt(math.log(math.log(D)))/math.log(D)**2
    cuts={Fraction(0) if period else Fraction(1,D)}
    for d in ns:
        for k in range(1,int(right*d)+1,2):
            if k/d<right:cuts.add(Fraction(k,int(d)))
    endpoints=[float(x) for x in sorted(cuts)]+[right]
    total=0.0
    for left,end in zip(endpoints[:-1],endpoints[1:]):
        mid=(left+end)/2
        residues=np.floor(ns*mid).astype(np.int64)%4
        S=np.isin(residues,[1,2]).astype(float)
        if period:
            value=float(co@(1-2*S));total+=value*value*(end-left)/4
        else:
            value=float(co@S);total+=value*value*(end-left)/(left*end)
    return total,len(endpoints)-1

def spectral(D):
    T=math.log(D);delta=math.sqrt(math.log(T))/T**2
    n,w,c,jordan=coefficients(D);ns=n[w!=0]
    q=np.r_[0,w/n**2]
    periodic=float(math.fsum(int(jordan[d])*float(q[d::d].sum())**2 for d in range(1,D+1,2)))
    cutoff=16*D;b=np.zeros(cutoff+1)
    for d in ns:b[d::2*d]+=w[d-1]
    k=np.arange(1,cutoff+1,2,dtype=float);amp=4/np.pi*b[1::2]/k;z=np.pi*k/2
    def primitive(t):
        y=z*t
        return -2*np.sin(y/2)**2/t+z*sici(y)[0]
    integrals=primitive(delta)-primitive(1/D)
    assert float(integrals.min())>=-1e-10
    budgets=[]
    for factor in (8,16):
        mask=k<=factor*D
        lower=float(np.sum(amp[mask]**2*integrals[mask])/4)
        represented=float(np.sum(amp[mask]**2)/2)
        residual=periodic-represented
        assert residual>=-2e-12
        tail=D*max(0,residual)
        budgets.append({'cutoff':factor*D,'spectral_lower_approximation':lower,'unrepresented_periodic_energy':residual,'analytic_tail_budget_evaluated_in_float64':tail,'diagnostic_upper_approximation':lower+tail})
    assert budgets[1]['spectral_lower_approximation']>=budgets[0]['spectral_lower_approximation']-1e-12
    assert budgets[1]['analytic_tail_budget_evaluated_in_float64']<=budgets[0]['analytic_tail_budget_evaluated_in_float64']+1e-12
    return periodic,budgets

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',default=str(HERE/'phase_numeric_checks.json'));args=parser.parse_args()
    mu,_=sieve(5000);convolution=np.zeros(5001,dtype=np.int64)
    for d in range(1,5001):convolution[d::d]+=int(mu[d])
    assert convolution[1]==1 and not np.any(convolution[2:])
    cases=[]
    for D,(old_zero,old_phase) in EXPECTED.items():
        zero,count,delta=cell_zero(D);periodic,budgets=spectral(D)
        assert abs(zero-old_zero)<2e-10
        assert abs(budgets[-1]['spectral_lower_approximation']-old_phase)<2e-10
        case={'D':D,'T':math.log(D),'delta':delta,'events':count,'phase_zero':zero,'periodic_energy':periodic,'spectral_truncations':budgets,'reported_phase_zero':old_zero,'reported_partial_phase_average':old_phase,'zero_difference':abs(zero-old_zero),'partial_mean_difference':abs(budgets[-1]['spectral_lower_approximation']-old_phase),'within_previous_T_ge_10_theorem_range':math.log(D)>=10}
        if D<=1000:
            other,cells=rational_cells(D)
            assert abs(other-zero)<2e-11
            case.update({'independent_rational_cell_zero':other,'independent_cell_count':cells,'independent_zero_residual':abs(other-zero)})
        cases.append(case)
    periodic_checks=[]
    for D in (10,30,100):
        gcd,_=spectral(D);cells,count=rational_cells(D,True)
        assert abs(gcd-cells)<2e-12
        periodic_checks.append({'D':D,'gcd_jordan_energy':gcd,'rational_cell_energy':cells,'cells':count,'residual':abs(gcd-cells)})
    report={'status':'PASSED_FINITE_DIAGNOSTICS','precision':'binary64','infinite_limit_machine_verified':False,'uniform_phase_zero_bound_proved':False,'tail_interval_certified':False,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'expectations_sha256':hashlib.sha256((HERE/'EXPECTATIONS.md').read_bytes()).hexdigest(),'sieve_exact_convolution_cases':5000,'phase_cases':cases,'periodic_energy_checks':periodic_checks,'comparison_tolerance':2e-10,'rational_cell_tolerance':2e-11,'periodic_energy_tolerance':2e-12}
    Path(args.output).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':report['status'],'D':[c['D'] for c in cases],'phase_zero':[c['phase_zero'] for c in cases],'partial_phase_average':[c['spectral_truncations'][-1]['spectral_lower_approximation'] for c in cases]}))
if __name__=='__main__':main()
