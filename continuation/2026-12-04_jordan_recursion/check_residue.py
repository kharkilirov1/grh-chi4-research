"""Verified on-line zero and the leading Mellin coefficient for the residual theorem."""
import sys
from pathlib import Path
from flint import acb,arb,ctx
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"2026-12-04_compatibility"))
from check_drift import first_root

def main():
    ctx.prec=160
    ch,r,der=first_root()  # repeats the Hardy bracket and the interval derivative test
    s=1+r
    c=acb(2)**(s/2-1)*(s/2).gamma()*(r-2).dirichlet_l(ch)/der
    # Independent numerator by the functional equation of the odd real character.
    v=3-r
    beta_v=(acb(2)/arb.pi())**v*v.gamma()*(arb.pi()*v/2).sin()*v.dirichlet_l(ch)
    c2=acb(2)**(s/2-1)*(s/2).gamma()*beta_v/der
    assert (c-c2).contains(0) and not (c+c2).contains(0) and abs(c)>0
    print("verified simple critical zero, height",r.imag.str(22))
    print("leading coefficient:",c.str(16)," magnitude:",abs(c).str(18))

if __name__=="__main__":
    main()
