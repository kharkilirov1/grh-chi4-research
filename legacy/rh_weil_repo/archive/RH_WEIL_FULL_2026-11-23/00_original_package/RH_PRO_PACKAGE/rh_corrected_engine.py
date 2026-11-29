"""Corrections for the supplied localized trigonometric matrices.

Call configure(Path('rh-weil-project')) before assemble_zeta/assemble_character.
This fixes a scalar archimedean shift and Fourier centering only. It is not
a convergence proof, a certified eigensolver, or a validation of all source code.
"""
import sys
from pathlib import Path
import mpmath as mp

def configure(source):
    sys.path.insert(0,str(Path(source)/'src/localized'))

def correction(c, q=1):
    if q not in (1,3,4):
        raise ValueError('Only zeta, chi_-3 and chi_4 are covered')
    L=mp.log(c); alpha=mp.mpf(1)/4 if q==1 else mp.mpf(3)/4
    old_B=(mp.euler+mp.log(4*mp.pi)+mp.log(q)-mp.log(mp.coth(L/2)))/2
    tail=mp.quad(lambda y:mp.exp(-2*alpha*y)/(1-mp.exp(-2*y)),[L,mp.inf])
    return mp.digamma(alpha)+mp.log(q/mp.pi)+2*tail+2*old_B

def _correct(d,c,q):
    delta=correction(c,q)
    d=dict(d); d['eps0_raw']=d['eps0']; d['eps0']+=delta
    if 'Qev' in d: d['Qev']=d['Qev']+delta*mp.eye(d['Qev'].rows)
    d['diagonal_correction']=delta; d['L']=mp.log(c)
    return d

def assemble_zeta(c,band_z,dps=50):
    from rh_weil_prolate_hp import assemble
    return _correct(assemble(c,band_z,dps),c,1)

def assemble_character(c,band_z,q=4,dps=50):
    from chimod import assemble_chi
    from chi3mod import assemble_chi3
    if q not in (3,4): raise ValueError('q must be 3 or 4')
    return _correct((assemble_chi if q==4 else assemble_chi3)(c,band_z,dps),c,q)

def centered_transform(z,d):
    """FT of centered periodic-basis state; removable poles evaluated by sinc.
    Overall normalization is immaterial for ratios and roots.
    """
    z=mp.mpc(z); L=d['L']
    def sinc(x): return mp.sin(x)/x if x else mp.mpf(1)
    return sum(x*((-1)**int(mp.nint(p*L/(2*mp.pi))))*L*sinc((z+p)*L/2)
               for x,p in zip(d['xi'],d['poles']))
