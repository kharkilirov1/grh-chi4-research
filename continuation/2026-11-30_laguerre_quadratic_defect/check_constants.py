"""Independent arithmetic/archimedean diagnostics, not interval certificates.
No coordinates of zeros are used. H=3000 is an inherited finite input."""
import argparse
import json
from pathlib import Path
import mpmath as mp

def compute(dps):
    with mp.workdps(dps):
        C0=(1-mp.exp(-6))/6
        A0=mp.log(4/mp.pi)+mp.digamma(mp.mpf(3)/4)
        def C(h):
            h=abs(h)
            return (mp.exp(-3*h)-mp.exp(-6+3*h))/6 if h<=1 else mp.mpf(0)
        def K(h):
            return mp.exp(-mp.mpf(3)*h/2)/(-mp.expm1(-2*h))
        def Ip(t): # integral_0^t exp(-v) C(v) dv, 0<=t<=1
            return (-mp.expm1(-4*t)/4-mp.exp(-6)*mp.expm1(2*t)/2)/6
        def Im(t): # integral_0^t exp(v) C(v) dv
            return (-mp.expm1(-2*t)/2-mp.exp(-6)*mp.expm1(4*t)/4)/6
        I=Ip(1)
        Ct=I+Im(1)
        s0=A0*C0+2*mp.quad(lambda h: K(h)*(C0-C(h)),[0,1])+2*C0*mp.quad(K,[1,mp.inf])
        def W(h):
            if h<=1:
                return 2*I-mp.exp(-h)*(I+Im(h))-mp.exp(h)*(I-Ip(h))
            return 2*I-mp.exp(-h)*Ct
        eps=A0*I+mp.quad(lambda h: K(h)*W(h),[0,1,mp.inf])
        # Euler product identity; L and L' evaluated without zeros.
        s=mp.mpf(3)/2
        def L(z):
            return mp.dirichlet(z,[0,1,0,-1])
        d0=-Ct*mp.diff(L,s)/L(s)
        s1=s0+2*(d0-eps)
        H=mp.mpf(3000);n=3000
        KH=mp.sqrt(s0/2*(s0-s1+s0/H**4*mp.exp(1/H**2)))
        D=s0*mp.exp((n+1)/H**2)*((n+1)/H**4+n**2/H**5)
        return {k:mp.nstr(v, min(45,dps-8)) for k,v in {
            "s0":s0,"s1":s1,"d0":d0,"epsilon0":eps,"K_3000":KH,
            "ratio":s0/KH,"Delta_upper_n3000":D,"C_transform_1":Ct}.items()}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True)
    args=parser.parse_args()
    out=Path(args.output)
    if out.exists():
        raise ValueError("Use a new output file")
    a=compute(55);b=compute(75)
    expected={"s0":"0.139126939886","s1":"0.136333088635","d0":"-0.015614154007",
              "epsilon0":"-0.014217228381","K_3000":"0.013940946437"}
    with mp.workdps(60):
        disagreement=max(abs(mp.mpf(a[k])-mp.mpf(b[k])) for k in a)
        assert disagreement<mp.mpf("1e-35"),str(disagreement)
        for k,v in expected.items():
            assert abs(mp.mpf(b[k])-mp.mpf(v))<mp.mpf("5.01e-13"),(k,b[k],v)
        assert mp.mpf(b["Delta_upper_n3000"])<mp.mpf("1.0311e-11")
    report={"status":"PASSED","kind":"high_precision_diagnostic_not_interval_certificate",
            "mpmath_version":mp.__version__,"precision_decimal_digits":[55,75],
            "input_height":3000,"input_height_recertified":False,"zero_coordinates_used":False,
            "results":b,"max_cross_precision_disagreement":str(disagreement),
            "scope":"The Delta value is the numerical upper-envelope evaluation at n=3000, not a measured actual defect or a GRH proof.",
            "GRH_proved":False}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    main()
