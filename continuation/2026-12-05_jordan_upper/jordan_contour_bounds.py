"""Outward-rounded checks for contour remainders and the compact interval 1<=Y<=2.
Needs only Python 3 and mpmath. Exponents in the contour bounds use natural logs.
"""
from mpmath import iv

iv.dps = 40
Q = iv.mpf
pi = iv.pi
h = pi/4
e = iv.exp(1)
u_max = Q(39000000)
height = Q(25000000)-2
cut = Q(320)

def log_exp_tail_bound(t, degree, decay):
    """Log of an integral upper bound for (t+3)^degree exp(-decay*t)."""
    rate = decay-degree/(t+3)
    assert rate > 0
    return degree*iv.log(t+3)-decay*t-iv.log(rate)

# Each bound includes BOTH conjugate contour pieces, divided by 2*pi.
assert ((Q('2.25')+Q('.04'))/Q('1.5')*
        iv.log(Q('1.52')*u_max)) < 28
mid = iv.log(4000*e/pi)+56+log_exp_tail_bound(cut,18,h)
high_horizontal = (iv.log(4000*e/pi)+56+18*iv.log(height+3)
                   +u_max/2-h*height)
far = (iv.log(1000*e*(1+u_max)/pi)+u_max/2+
       log_exp_tail_bound(height,4,h))
W = 2+iv.log(cut+3)/2
low_horizontal = (iv.log(20000*e/(Q('.6')*pi))+5*iv.log(cut+3)+5*W-h*cut)
left_tail = iv.log(200/pi)+log_exp_tail_bound(cut,2,pi/8)
for name, value in [('middle',mid),('outer horizontal',high_horizontal),
                    ('right tail',far),('low horizontal',low_horizontal),
                    ('left tail',left_tail)]:
    print(name, 'log of relative error upper bound:',value)
    assert value < -50
total = sum(iv.exp(x) for x in (mid,high_horizontal,far,low_horizontal,left_tail))
print('combined normalized error upper bound:',total)
assert total < Q('1e-14')

assert (Q(3)/4)*(Q(23)/4)*iv.exp(-Q(1)/8)>6*(pi*pi/8-1)
# Exact J2(r), determined by its primitive-pair definition for these small integers.
from math import gcd
j2 = {r:sum(gcd(gcd(a,b),r)==1 for a in range(1,r+1) for b in range(1,r+1))
      for r in range(1,33,2)}
worst = Q(0)
for k in range(512):
    y = 1+Q([k,k+1])/512
    value = sum((1 if r%4==1 else -1)*r*j2[r]*iv.exp(-r*r/(2*y*y))
                for r in j2)
    # All odd r through 31 were included, 32 is even. Integral tail starts at 32.
    tail = y*y*(32**2+2*y*y)*iv.exp(-32**2/(2*y*y))
    upper = ((value+tail)/(y*iv.sqrt(y))).b
    if upper>worst: worst=upper
print('upper on 512 intervals covering [1,2]:',worst)
assert worst < Q('.4')
spectral_upper=Q('0.579290751627015')
assert spectral_upper+total < Q('0.579290752')
assert spectral_upper+total+3/(Q(10)**7)**Q('1.5') < Q('0.579290752')

# Differentiate the normalized inverse Mellin integral at a fixed contour.
# Each integrand then gains at most |t|+3.
dm = iv.log(4000*e/pi)+56+log_exp_tail_bound(cut,19,h)
do = high_horizontal+iv.log(height+3)
df = (iv.log(1000*e*(1+u_max)/pi)+u_max/2+
      log_exp_tail_bound(height,5,h))
dl = low_horizontal+iv.log(cut+3)
dt = iv.log(200/pi)+log_exp_tail_bound(cut,3,pi/8)
d_total=sum(iv.exp(x) for x in (dm,do,df,dl,dt))
assert d_total<Q('1e-14')
print('normalized derivative error upper bound:',d_total)

# For every Y>=1, exact dual L(Y) is strictly negative.
tail_margin=6*((Q(80)/81)/(1-Q(1)/9+Q(1)/25)-1)-10*(pi**4/96-1)
assert (4/pi**2)*tail_margin>Q('.09')
print('uniform lower bound for -L(Y):',(4/pi**2)*tail_margin)
assert Q('.05574')+3*iv.exp(-9)+total<Q('.057')
assert Q('.602')+iv.exp(-9)*(Q('4.5')+10*(8/pi**2)*(pi**4/96)*iv.exp(-12))+d_total<Q('.604')
assert Q('.11')*Q('.52355')>Q('.057')
assert Q('.52355')*6*iv.sqrt(1-Q('.11')**2)>Q('3.1')
