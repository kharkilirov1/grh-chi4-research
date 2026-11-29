"""Independent diagnostic checks, distinct from the interval certificates.

Checks Euler--Maclaurin enclosures against mpmath's own special functions,
and piecewise symbolic image norms against direct high-precision quadrature.
"""
from pathlib import Path
from fractions import Fraction
import json
import mpmath as mp
import certify_continuum as cc

BASE=Path(__file__).resolve().parent


def run():
    mp.mp.dps=180
    mp.iv.dps=120
    Bs=cc.bernoulli_numbers(96)
    for t in [0,1,100,1000]:
        z=mp.mpf(3)/4+1j*t
        iz=mp.iv.mpc(mp.iv.mpf(3)/4,t)
        a,b=cc.digest(iz,48,160,Bs)
        for computed,reference in [(a,mp.digamma(z)),(b,mp.polygamma(1,z))]:
            for part,ref in [(computed.real,reference.real),(computed.imag,reference.imag)]:
                assert mp.mpf(part._mpi_[0])<=ref<=mp.mpf(part._mpi_[1])
    records=[]
    for stem in ['continuum_q4_c10_M40_Z320_J24_p85','continuum_q4_c14_M120_Z960_J28_p95']:
        mp.mp.dps=100
        rec=json.loads((BASE/(stem+'.json')).read_text())
        vec=json.loads((BASE/(stem+'_vectors.json')).read_text())
        bridge=json.loads((BASE/(stem+'_prolate_bridge.json')).read_text())
        c=rec['c'];a=mp.log(c)/2;lam=mp.sqrt(c)
        p=[mp.mpf(x) for x in vec['prolate_coeff']]
        chi=lambda n:1 if n%4==1 else -1 if n%4==3 else 0
        active=[n for n in range(1,c+1) if chi(n)]
        breaks=sorted(set([mp.mpf(0),a]+[abs(a-mp.log(n)) for n in active]))
        norm2=mp.mpf(0)
        for left,right in zip(breaks,breaks[1:]):
            middle=(left+right)/2
            plus=[n for n in active if n<lam*mp.exp(-middle)]
            minus=[n for n in active if n<lam*mp.exp(middle)]
            def g(t):
                eplus=mp.exp(t/2)*sum(chi(n)*mp.polyval(p[::-1],n*mp.exp(t)/lam) for n in plus)
                eminus=mp.exp(-t/2)*sum(chi(n)*mp.polyval(p[::-1],n*mp.exp(-t)/lam) for n in minus)
                return (eplus+eminus)/2
            norm2+=2*mp.quad(lambda t:g(t)**2,[left,right])
        lo,hi=[mp.mpf(Fraction(x).numerator)/Fraction(x).denominator for x in bridge['arithmetic_norm_squared']]
        assert lo<=norm2<=hi
        records.append(dict(c=c,direct_quadrature_norm_squared=str(norm2),enclosed_by_symbolic_interval=True))
        print('quadrature check',c,'PASS',flush=True)
    result=dict(status='PASS',kind='independent numerical diagnostics; interval proofs are separate',special_function_arguments=[0,1,100,1000],quadrature=records)
    (BASE/'independent_checks.json').write_text(json.dumps(result,indent=2))
    print('all independent checks PASS',flush=True)


if __name__=='__main__':run()
