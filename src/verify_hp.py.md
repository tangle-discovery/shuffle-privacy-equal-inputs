# src/verify_hp.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
import numpy as np, math, sys, itertools, mpmath as mp
from scipy.optimize import minimize
mp.mp.dps=50
sys.argv=[sys.argv[0],'3',sys.argv[1],sys.argv[2],'1',sys.argv[3],sys.argv[4]]
n=int(sys.argv[2]);k=int(sys.argv[3]);eps0=float(sys.argv[5]);epsf=float(sys.argv[6])
exec(open('scan_counts.py').read().split('best=(-1,None)')[0])
e=math.exp(eps0); g=math.exp(epsf); R0,R1=ref(n,e); r=hs(R0,R1,g)
def obj(th):
    P=param(th,e)
    if not isdp(P,e): return 1.0
    A0,A1=laws(*P); return -(hs(A0,A1,g)-r)
bb=(-9,None)
for rep in range(30):
    res=minimize(obj,rng.standard_normal(4*k)*2,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-12,'fatol':1e-14})
    if -res.fun>bb[0]: bb=(-res.fun,res.x)
P=param(bb[1],e); print('float diff',bb[0]); print(np.array(P))
# high precision
E=mp.e**mp.mpf(eps0); G=mp.e**mp.mpf(epsf)
Pm=[[mp.mpf(x) for x in row] for row in P]
Pm=[[x/sum(row) for x in row] for row in Pm]
def lawhp(b):
    A={}
    for c in comps:
        w=mp.factorial(n-1)
        for j,cj in enumerate(c): w=w/mp.factorial(cj)*Pm[2][j]**cj
        for j in range(k):
            o=tuple(np.array(c)+np.eye(k,dtype=int)[j]); A[o]=A.get(o,0)+w*Pm[b][j]
    return A
A0=lawhp(0);A1=lawhp(1)
lhs=sum(max(A0[o]-G*A1[o],0) for o in A0)
q=1/(E+1); P0={};P1={}
for c in range(n):
    pc=mp.binomial(n-1,c)*(2*q)**c*(1-2*q)**(n-1-c)
    for a in range(c+1):
        pa=pc*mp.binomial(c,a)/2**c
        for d,pd in ((1,E*q),(0,q)):
            k0=(a+d,c-a+1-d); k1=(a+1-d,c-a+d)
            P0[k0]=P0.get(k0,0)+pa*pd; P1[k1]=P1.get(k1,0)+pa*pd
rhs=sum(max(P0.get(o,0)-G*P1.get(o,0),0) for o in set(P0)|set(P1))
print('hp lhs',mp.nstr(lhs,30)); print('hp rhs',mp.nstr(rhs,30)); print('diff',mp.nstr(lhs-rhs,10))
# DP check
print('maxratio/e', max(float(Pm[i][z]/Pm[j][z]/E) for i in range(3) for j in range(3) for z in range(k)))
```
