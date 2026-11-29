"""Finite basis and complex-point probe; numerical evidence, not certification."""
import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
import mpmath as mp
import rh_corrected_engine as eng
eng.configure(ROOT/'rh_audit_input/rh-weil-project')
OUT=Path(__file__).parent
mp.mp.dps=80
ZS=['0','0.7','1.4','2','3.1','4.3','7.5','8.6','1j','2j','5j','3+1j','5+2j','8+1j']
def parse(s):
    z=complex(s);return mp.mpc(str(z.real),str(z.imag))
def Lam(z):
    s=mp.mpf('0.5')+1j*z
    beta=mp.power(4,-s)*(mp.zeta(s,mp.mpf(1)/4)-mp.zeta(s,mp.mpf(3)/4))
    return mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*beta
def txt(z):return [mp.nstr(mp.re(z),65),mp.nstr(mp.im(z),65)]
def run(c,band,dps=80):
    mp.mp.dps=dps;t=time.time();d=eng.assemble_character(c,band,4,dps)
    F0=eng.centered_transform(2,d);L0=Lam(2)
    vals={}
    for zs in ZS:
        z=parse(zs);F=eng.centered_transform(z,d)/F0;T=Lam(z)/L0
        vals[zs]={'F':txt(F),'Lambda':txt(T),'ratio':txt(F/T),'error':mp.nstr(abs(F-T),65)}
    coeffs={str(k):txt(mp.diff(lambda z:eng.centered_transform(z,d)/F0,0,n=k)/mp.factorial(k)) for k in [0,2,4]}
    rec={'c':c,'band':band,'dps':dps,'basis_dim':(len(d['xi'])+1)//2,'eps0':mp.nstr(d['eps0'],65),'values':vals,'coefficients':coeffs,'xi':[txt(x) for x in d['xi']],'poles':[txt(x) for x in d['poles']],'seconds':time.time()-t}
    (OUT/f'c{c}_b{band}_p{dps}.json').write_text(json.dumps(rec,indent=2))
    E=max(mp.mpf(v['error']) for v in vals.values());print(c,band,'eps',mp.nstr(d['eps0'],9),'E',mp.nstr(E,7),'rat0',vals['0']['ratio'][0][:22],'sec',round(time.time()-t,1),flush=True)
if __name__=='__main__':
    configs=[(int(q.split(':')[0]),int(q.split(':')[1]),int(q.split(':')[2])) for q in sys.argv[1:]] or [(8,40,70),(15,40,70),(21,40,70),(8,70,70),(15,70,70),(21,70,70),(30,70,90),(30,100,90),(40,100,110)]
    for config in configs:run(*config)
