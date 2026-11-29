import sys, json, glob, mpmath as mp
mp.mp.dps=60
def Phi(t):
    t=abs(t); y=mp.e**(2*t)
    th=sum((1 if n%4==1 else -1)*n*mp.e**(-mp.pi*n*n*y/4) for n in range(1,80,2))
    return 2*mp.e**(1.5*t)*th
kappa=mp.mpf('1.22579200467')
if __name__=="__main__":
 for c in map(int,sys.argv[1:]):
      p=sorted(glob.glob(f'min_c{c}_N*.json'),key=lambda p:-int(p.split('_N')[1].split('.')[0]))[0]
      d=json.load(open(p)); v=[mp.mpf(x) for x in d['v']]; N=len(v)-1
      L=mp.log(c); a=L/2; tn=[1]+[mp.sqrt(2)]*N; nv=mp.sqrt(sum(x*x for x in v))
      f=lambda t: sum(v[n]*tn[n]*(-1)**n*mp.cos(2*mp.pi*n*t/L) for n in range(N+1))/mp.sqrt(L)/nv
      s0=mp.sign(f(0)); T=mp.pi*c/2
      print(f'c={c} N={N} a={mp.nstr(a,5)} T_c={mp.nstr(T,4)}  1/T_c={mp.nstr(1/T,3)}')
      for s in ['0','0.002','0.005','0.01','0.02','0.04','0.08','0.15','0.3','0.6',str(float(a))]:
          s=mp.mpf(s); t=a-s
          r=s0*f(t)/(kappa*Phi(t))
          print(f'   s=a-t={mp.nstr(s,4):>7}  T_c*s={mp.nstr(T*s,4):>7}  v/(kPhi)={mp.nstr(r,6):>12}   kPhi={mp.nstr(kappa*Phi(t),4)}')
