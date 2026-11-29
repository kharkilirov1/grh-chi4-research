"""Check the known Montgomery--Taylor extremal constant, not a new RH bound."""
import json
import mpmath as mp
mp.mp.dps=50
k=mp.sqrt(2)
A=1/(k*mp.sin(k/2))
f=lambda x:A*mp.cos(k*x)
Q=lambda u:A*A/2*((1-u)*mp.cos(k*u)+mp.sin(k*(1-u))/k)
J=Q(0)+2*mp.quad(lambda u:u*Q(u),[0,1])
C=mp.mpf('.5')+mp.cot(1/mp.sqrt(2))/mp.sqrt(2)
print(json.dumps({'mass':str(mp.quad(f,[-mp.mpf('.5'),mp.mpf('.5')])),
 'J_by_convolution':str(J),'C_MT':str(C),'difference':str(J-C),
 'proportion':str(2-C),'constant_density_proportion':str(mp.mpf(2)/3),
 'coercivity_on_zero_mean':str(1-2/mp.pi**2)},indent=2))
