# src/explore.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
import numpy as np, itertools, math
from math import comb
def dist(n,e,p):
    # returns dict (n0,n1)->(P0,P1)
    # others: multinomial n-1 with (p,p,1-2p)
    oth={}
    m=n-1
    for a in range(m+1):
        for b in range(m+1-a):
            oth[(a,b)]=math.factorial(m)/(math.factorial(a)*math.factorial(b)*math.factorial(m-a-b))*p**a*p**b*(1-2*p)**(m-a-b)
    y0=[e*p,p,1-(e+1)*p]; y1=[p,e*p,1-(e+1)*p]
    P0={};P1={}
    for (a,b),w in oth.items():
        for k,(d0,d1) in enumerate([(1,0),(0,1),(0,0)]):
            key=(a+d0,b+d1)
            P0[key]=P0.get(key,0)+w*y0[k]; P1[key]=P1.get(key,0)+w*y1[k]
    keys=sorted(P0)
    return np.array([P0[k] for k in keys]),np.array([P1[k] for k in keys]),keys
def hs(P,Q,g): return np.maximum(P-g*Q,0).sum()
import sys
best=None
for n in range(2,12):
  for eps in [0.1,0.25,0.5,0.75,1,1.5,2,3,4]:
    e=math.exp(eps); ps=1/(e+1)
    Ps0,Ps1,_=dist(n,e,ps)
    for frac in np.linspace(0.05,0.999,40):
        p=frac*ps
        P0,P1,_=dist(n,e,p)
        gs=np.concatenate([P0/np.maximum(P1,1e-300),Ps0/np.maximum(Ps1,1e-300),np.exp(np.linspace(-eps*1.2,eps*1.2,200))])
        for g in gs:
            if not np.isfinite(g): continue
            d=hs(P0,P1,g)-hs(Ps0,Ps1,g)
            if best is None or d>best[0]: best=(d,n,eps,frac,g)
            if d>1e-12: print("VIOL",n,eps,frac,math.log(g),d)
print(best)
```
