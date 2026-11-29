import json, mpmath as mp
mp.mp.dps=30
q=5; CH=[0,1,-1,-1,1]
def Zf(t):
    s=mp.mpf('0.5')+1j*t
    th=mp.im(mp.loggamma(s/2))+t/2*mp.log(q/mp.pi)
    return mp.re(mp.exp(1j*th)*mp.dirichlet(s,CH))
zs=[]; t=mp.mpf('0.3'); h=mp.mpf('0.06'); pv=Zf(t)
while t<200:
    t2=t+h; cv=Zf(t2)
    if pv*cv<0: zs.append(mp.findroot(Zf,(t,t2),solver='anderson'))
    t,pv=t2,cv
json.dump([str(z) for z in zs],open('chi5_zeros_T200.json','w'))
NT=lambda T: T/(2*mp.pi)*mp.log(q*T/(2*mp.pi*mp.e))
print('chi5 zeros to 200:',len(zs),' smooth N(200)=',mp.nstr(NT(200),6),' first:',[mp.nstr(z,8) for z in zs[:4]])
d=json.load(open('q5min_c10_N60.json')); c=d['c']; v=[mp.mpf(x) for x in d['v']]
L=mp.log(c); a=L/2; tn=[1]+[mp.sqrt(2)]*(len(v)-1); w=[v[n]*tn[n] for n in range(len(v))]; b=[2*mp.pi*n/L for n in range(len(v))]
F=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(w[n]/(z*z-b[n]**2) for n in range(len(v)))
S=2*sum(abs(F(g))**2 for g in zs)
dens=lambda g: mp.log(q*g/(2*mp.pi))/(2*mp.pi)
tail=2*mp.quad(lambda g: dens(g)*abs(F(g))**2,[200+k*mp.pi/a for k in range(0,int(20000*a/mp.pi),40)]+[20000])
eps=mp.mpf(d['eps'])
print('c=10: sum over zeros/lambda0 =',mp.nstr(S/eps,6),'  (+integral tail)/lambda0 =',mp.nstr((S+tail)/eps,6))
print('zero displacement first 5:',[mp.nstr(abs(mp.findroot(F,g)-g),3) for g in zs[:5]])
