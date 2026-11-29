"""Interval check of the two odd tail bounds; no claim about full positivity."""
from pathlib import Path
import sys
import json
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).parent / 'defect' / 'engine'))
import cert7
from flint import arb, acb, ctx

ctx.prec = 256
cert7.iv.dps = 65
c = Fraction(125, 4)
p = cert7.components('chi4', c, 0, step=3)
L = cert7.iv2arb(p['L'])
B = cert7.iv2arb(p['B'])
pi = arb.pi()
g_old = pi / (1 - (-3*L/2).exp())
g_half = g_old/2

def beta(M, g):
    h = (4/pi).log() + acb(arb(3)/4, pi*(M+1)/L).digamma().real
    return h - B - g

def first_positive(g):
    lo, hi = 0, 10000
    assert beta(lo, g) < 0 and beta(hi, g) > 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        v = beta(mid, g)
        if v > 0:
            hi = mid
        elif v < 0:
            lo = mid
        else:
            raise ArithmeticError('undecided interval')
    return {'M': hi, 'beta_at_M': beta(hi,g).str(20),
            'beta_at_M_minus_one': beta(hi-1,g).str(20)}

result = {
    'prediction_before_computation': 'Replacing g by g/2 increases every beta by g/2; this is only tail coercivity, not a full certificate.',
    'c': str(c), 'step': 3, 'B_exact': str(p['Bex']),
    'B': B.str(20), 'g_old': g_old.str(20), 'g_half': g_half.str(20),
    'first_positive_old': first_positive(g_old),
    'first_positive_half': first_positive(g_half),
    'rows': [{'M': M, 'beta_old': beta(M,g_old).str(20),
              'beta_half': beta(M,g_half).str(20)}
             for M in (300,500,700,900,1200,1600,4050)]
}
out = Path(__file__).with_suffix('.json')
out.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
