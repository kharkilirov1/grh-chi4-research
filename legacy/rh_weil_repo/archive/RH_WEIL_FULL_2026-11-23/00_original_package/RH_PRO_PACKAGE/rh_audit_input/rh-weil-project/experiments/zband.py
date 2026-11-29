import mpmath
import rh_weil_prolate_hp as E
G1=mpmath.mpf("14.134725141734693790457251983562470270784257115699")
def err(c,band,dps):
    mpmath.mp.dps=dps
    d=E.assemble(c,band,dps); xi,poles=d["xi"],d["poles"]
    g=lambda z: sum(xi[n]/(z-poles[n]) for n in range(len(xi)))
    return abs(mpmath.findroot(g, mpmath.mpf("14.1347"))-G1)
print("c=10, increasing band (dps=60):")
for band in [30,40,50,60]:
    e=err(10,band,60)
    print(f"  band={band}: log10|err| = {float(mpmath.log10(e)):.2f}")
