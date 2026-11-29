#!/usr/bin/env python3
"""Independent period-12 integrals for V=span(G1), plus exact twin examples."""
import hashlib,json
from pathlib import Path
import flint
from flint import arb,ctx,fmpq

H=Path(__file__).resolve().parent
ctx.prec=224

def enc(x):
    return {'arb':str(x),'lower_rational':str(x.lower().fmpq()),'upper_rational':str(x.upper().fmpq())}

S4=[0,1,1,0]
S12=[0,1,1,1,1,0,0,-1,-1,-1,-1,0]
weights=[((arb(j+1)/12).digamma()-(arb(j)/12).digamma())/12 for j in range(1,13)]
normG=sum((S4[j%4]**2*weights[j-1] for j in range(1,13)),arb(0))
meanH=sum((S12[j%12]*weights[j-1] for j in range(1,13)),arb(0))
normH=sum((S12[j%12]**2*weights[j-1] for j in range(1,13)),arb(0))
mixed=sum((S4[j%4]*S12[j%12]*weights[j-1] for j in range(1,13)),arb(0))
mean_closed=(arb(2)+arb(3).sqrt()).log()/arb(3).sqrt()
mixed_closed=mean_closed/2+arb(3).log()/4
assert (normG-arb.pi()/4).contains(0)
assert (normH-arb.pi()/(2*arb(3).sqrt())).contains(0)
assert (meanH-mean_closed).contains(0)
assert (mixed-mixed_closed).contains(0)
values={'mean_H12':mean_closed,'norm_H12_squared':arb.pi()/(2*arb(3).sqrt()),
        'mixed_G1_H12':mixed_closed,'delta':1-arb.pi()/4,
        'eta':mean_closed-mixed_closed,
        'epsilon':arb.pi()/(2*arb(3).sqrt())-4*mixed_closed**2/arb.pi()}
cert=json.loads((H.parent/'main_sign_test/INTERVAL_COUNTEREXAMPLE.json').read_text())
def dec(obj):
    lo=fmpq(obj['lower_rational']);hi=fmpq(obj['upper_rational'])
    return arb((lo+hi)/2,(hi-lo)/2)
e=dec(cert['e']);drop=dec(cert['states'][0]['delta'])-dec(cert['states'][1]['delta'])
twins=[]
for q in [fmpq(9,10),fmpq(1,3)]:
    lam=arb(q)
    twins.append({'lambda_exact':str(q),'e_k3_d19_twin':enc(lam*e),
       'delta_drop_k3_twin':enc(lam**2*drop),
       'limit_of_paired_mobius_sum_if_original_converges':enc(lam*drop),
       'paired_sum_to_twin_delta_drop_ratio':enc(1/lam)})
result={'status':'PASSED','grh_proved':False,'claim_4a_verdict':'верно',
    'claim_4a_status':'вычислено — строгие интервалы; доказано — замкнутые формулы',
    'claim_4b_verdict':'верно при изометрии T с T*1=lambda*1 и преобразованных G,H,V',
    'claim_4b_status':'доказано — тождества для каждой конечной суммы; предел только при его существовании',
    'values':{k:enc(v) for k,v in values.items()},
    'period12_control':{'norm_G1_squared':enc(normG),'mean_H12':enc(meanH),
        'norm_H12_squared':enc(normH),'mixed_G1_H12':enc(mixed)},
    'twins':twins,'precision_bits':ctx.prec,'python_flint':flint.__version__,
    'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(H/'CLAUDE_A_B_CERTIFICATE.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
for k in ['delta','eta','epsilon']:print(k,values[k])
print('PASSED')
