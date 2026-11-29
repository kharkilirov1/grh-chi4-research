"""Independent audit probes; original archive is not modified.
Usage: python rh_audit_checks.py --source PATH
Requires mpmath, numpy. Results go to stdout as JSON.
"""
import argparse, json, sys
from pathlib import Path
import mpmath as mp
import numpy as np

p=argparse.ArgumentParser(); p.add_argument('--source',type=Path,required=True)
args=p.parse_args()
sys.path.insert(0,str(args.source/'src/localized'))
sys.path.insert(0,str(args.source/'src/screw'))
from rh_weil_prolate_hp import assemble
from chimod import assemble_chi
from chi3mod import assemble_chi3
from rh_weil_screw import g_arith
mp.mp.dps=40
out={}

# Direct Weil functional on f(y)=(1-|y|/L)+, from its definition.
c=5; d=assemble(c,20,40); L=d['L']
gr=lambda y: mp.exp(y/2)/(mp.exp(y)-mp.exp(-y))
C=mp.euler+mp.log(4*mp.pi)
arch_direct=-C-mp.quad(lambda y:2*((1-y/L)-mp.exp(-y/2))*gr(y),[0,L])+mp.quad(lambda y:2*mp.exp(-y/2)*gr(y),[L,mp.inf])
b=(C-mp.log((mp.exp(L)+1)/(mp.exp(L)-1)))/2
arch_code=-2*b+2/L*mp.quad(lambda y:y*gr(y),[0,L])
pole=mp.quad(lambda y:2*(1-y/L)*(mp.exp(y/2)+mp.exp(-y/2)),[0,L])
prime=sum(2*mp.log(p)/mp.sqrt(n)*(1-mp.log(n)/L) for n,p in [(2,2),(3,3),(4,2),(5,5)])
delta=arch_direct-arch_code
out['weil_constant_test']={k:str(v) for k,v in dict(c=c,code_Q00=d['Qev'][0,0],direct_Q00=pole+arch_direct-prime,diagonal_shift=delta,code_min=d['eps0'],corrected_min=d['eps0']+delta).items()}

# Centering a Fourier transform removes a frequency-dependent phase.
def lam(z):
 s=mp.mpf('.5')+1j*z
 return mp.re((4/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*4**(-s)*(mp.zeta(s,mp.mpf('.25'))-mp.zeta(s,mp.mpf('.75'))))
z0=mp.mpf(2); zs=list(map(mp.mpf,['.7','1.4','3.1','4.3','7.5','8.6']))
out['centering']=[]
for c in [8,11,15,21]:
 d=assemble_chi(c,40,40); L=mp.log(c)
 def V(z): return (mp.exp(1j*z*L)-1)*sum(x/(z+p) for x,p in zip(d['xi'],d['poles']))
 v0=V(z0)
 old=[V(z)/v0 for z in zs]
 new=[v*mp.exp(-1j*(z-z0)*L/2) for z,v in zip(zs,old)]
 target=[lam(z)/lam(z0) for z in zs]
 out['centering'].append(dict(c=c,old_max_error=str(max(abs(x-t) for x,t in zip(old,target))),centered_max_error=str(max(abs(x-t) for x,t in zip(new,target))),centered_max_imag=str(max(abs(mp.im(x)) for x in new))))
 out['centering'][-1]['chi4_raw_eigenvalue']=str(d['eps0'])
 tail=mp.quad(lambda y:mp.exp(-y/2)/(mp.exp(y)-mp.exp(-y)),[L,mp.inf])
 def shift(q):
  b=(mp.euler+mp.log(4*mp.pi)+mp.log(q)-mp.log(mp.coth(L/2)))/2
  return mp.digamma(mp.mpf('.75'))+mp.log(q/mp.pi)+2*tail+2*b
 out['centering'][-1]['chi4_corrected_eigenvalue']=str(d['eps0']+shift(4))
 d3=assemble_chi3(c,40,40)
 out['centering'][-1]['chi3_corrected_eigenvalue']=str(d3['eps0']+shift(3))

out['screw_values']={str(t):str(-g_arith(mp.mpf(t))) for t in ['0','.464002','.693147180559945309417232121458','1','8.04']}

# Synthetic off-line pair: the genuine conjugate pairing has a negative direction.
# Algebraic evaluation witness to illustrate the pairing (not a zeta test).
a=1j; b=-1j
out['off_line_pair']={'F(z)':str(a),'F(conjugate(z))':str(b),'genuine_pair':str(2*mp.re(a*mp.conj(b))),'incorrect_sum_abs_squares':str(abs(a)**2+abs(b)**2)}

# Basis-invariant moment bound for a Hermitian matrix: n+ >= tr(H)^2/tr(H^2)
# when tr(H)>0. A shift changes the question and cannot be silently ignored.
H=np.diag([3.,2.,-1.]); tr=np.trace(H); hs=np.trace(H@H)
out['moment_sanity']={'trace':float(tr),'HS_squared':float(hs),'positive_count':2,'positive_count_lower_bound':float(tr*tr/hs)}
print(json.dumps(out,indent=2))
