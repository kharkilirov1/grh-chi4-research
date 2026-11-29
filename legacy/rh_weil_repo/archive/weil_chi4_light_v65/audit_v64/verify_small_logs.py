"""Exact integer comparisons of saved pivot intervals (all P=700)."""
from pathlib import Path
import json
H=Path(__file__).resolve().parent
def load(name):
 d={};p={}
 for l in (H/(name+'.out')).read_text().splitlines():
  a=l.split()
  if a[0]=='PIVOT':p[int(a[1])]=tuple(map(int,a[2:]))
  elif a[0] in ('pivot','min_pivot'):d[a[0]]=tuple(map(int,a[1:]))
  elif a[0] in ('STATUS','row'):d[a[0]]=a[1]
 return d,p
r=[]
for sec,suf in [('even','struct'),('odd','structured')]:
 a,x=load('raw_'+sec+'_'+suf);b,y=load('raw_'+sec+'_dense')
 assert a['STATUS']==b['STATUS']=='PASS' and len(x)==len(y)==133 and x.keys()==y.keys()
 assert all(max(x[k][0],y[k][0])<=min(x[k][1],y[k][1]) for k in x)
 r.append(dict(test='raw_'+sec,passed=True,pivots=133,relation='interval intersection'))
a,x=load('raw_even_lower');b,y=load('raw_even_upper');c,z=load('raw_even_dense')
assert a['STATUS']==b['STATUS']==c['STATUS']=='PASS' and len(x)==len(y)==len(z)==133
assert all(max(x[k][0],z[k][0])<=min(y[k][1],z[k][1]) for k in z)
r.append(dict(test='raw_even_rounded',passed=True,pivots=133,relation='dense interval intersects rigorous lower/upper bracket'))
a,x=load('same_even_lower');b,y=load('same_even_upper');c,z=load('same_even_dense')
assert a['row']==b['row']==c['row']=='128' and len(x)==len(y)==len(z)==128
assert all(x[k][0]<=z[k][0]<=z[k][1]<=y[k][1] for k in z)
assert a['pivot'][0]<=c['pivot'][0]<=c['pivot'][1]<=b['pivot'][1]<0
r.append(dict(test='same_tail_comparison',passed=True,positive_pivots=128,failed_row=128,relation='all dense intervals enclosed; failing pivot strictly negative in all three'))
print(json.dumps(r,indent=2))
