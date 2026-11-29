"""Recheck only the critical zero needed for the norm-obstruction proof."""
from pathlib import Path
import json
import flint
from flint import arb, acb, ctx, dirichlet_char, fmpq

HERE = Path(__file__).resolve().parent
ctx.prec = 256
source = json.loads((HERE/'input/first_zero_certificate_excerpt.json').read_text())[0]
left, right = map(fmpq, source['bracket'])
c4, c12 = dirichlet_char(4, 3), dirichlet_char(12, 11)
assert c4.is_primitive() and c4.conductor() == 4 and c4.parity() == 1
assert c12.is_primitive() and c12.conductor() == 12 and c12.parity() == 0
zleft, zright = c4.hardy_z(arb(left)), c4.hardy_z(arb(right))
assert zleft.imag.contains(0) and zright.imag.contains(0)
assert zleft.real > 0 and zright.real < 0
t = arb((left+right)/2, (right-left)/2)
l12 = c12.l(acb(arb(1)/2, t))
assert l12.real > 1

def iv(x):
    return {'arb':str(x),'lower_rational':str(x.lower().fmpq()),
            'upper_rational':str(x.upper().fmpq())}

report = {'status':'PASSED','scope':'One critical-line zero exists by opposite Hardy-Z signs; L12 nonzero on the entire ordinate interval. No global GRH claim.',
          'bits':ctx.prec,'python_flint':flint.__version__,'bracket':[str(left),str(right)],
          'hardy_left_real':iv(zleft.real),'hardy_right_real':iv(zright.real),
          'ordinate':iv(t),'L12_real_whole_interval':iv(l12.real),
          'L12_imag_whole_interval':iv(l12.imag)}
(HERE/'critical_zero_recheck.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
