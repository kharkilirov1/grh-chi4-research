# certified min of chi4 S_sigma on a window [x0,x1]: grid min - Lip*h/2
import sys, mpmath as mp
sys.argv=['g','chi4',sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]]
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'geomS2.py')).read().split('xmax = mp.mpf')[0]; exec(src)
sig=mp.mpf(sys.argv[2]); x0=mp.mpf(sys.argv[3]); x1=mp.mpf(sys.argv[4]); n=int(sys.argv[5])
lip=mp.psi(1,(sig+1)/2)/2+B2(sig); h=(x1-x0)/(n-1)
vals=[(S(sig,x0+k*h),x0+k*h) for k in range(n)]; v,x=min(vals)
print(f'chi4 sigma={sig} window [{x0},{x1}]: grid min={mp.nstr(v,7)} at {mp.nstr(x,6)}, certified >= {mp.nstr(v-lip*h/2,6)} (Lip={mp.nstr(lip,4)}, h={mp.nstr(h,3)})',flush=True)
