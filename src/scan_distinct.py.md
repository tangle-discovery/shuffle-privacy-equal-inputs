# src/scan_distinct.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
# identical non-adaptive randomizer, all n inputs distinct: X_b=(x^b,x_2..x_n). Output = multiset (counts).
import numpy as np, math, sys, itertools
from scipy.optimize import minimize
from opt2 import ref, hs
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); k=int(sys.argv[3]); reps=int(sys.argv[4])
m=n+1
def polymul(A,row):
    # A: array shape (n+1,)*k ; multiply by sum_z row[z] t_z
    out=np.zeros_like(A)
    for z in range(k):
        sl_src=[slice(None)]*k; sl_dst=[slice(None)]*k
        sl_src[z]=slice(0,n); sl_dst[z]=slice(1,n+1)
        out[tuple(sl_dst)]+=row[z]*A[tuple(sl_src)]
    return out
def laws(P):
    base=np.zeros((n+1,)*k); base[(0,)*k]=1
    for i in range(2,m): base=polymul(base,P[i])
    return polymul(base,P[0]).ravel(), polymul(base,P[1]).ravel()
def param(th,e):
    th=th.reshape(m+1,k); P=[]
    for r in range(m):
        l=th[0]+math.log(e)*(1/(1+np.exp(-th[r+1]))-0.5); p=np.exp(l); P.append(p/p.sum())
    return P
def isdp(P,e): 
    M=np.array(P); return (M.max(0)<=e*M.min(0)).all()
for eps0 in [0.5,1.0,2.0,3.0]:
    e=math.exp(eps0); R0,R1=ref(n,e)
    for epsf in [0.0,0.25*eps0,0.5*eps0,0.75*eps0]:
        g=math.exp(epsf); r=hs(R0,R1,g)
        def obj(th):
            P=param(th,e)
            if not isdp(P,e): return 1.0
            A0,A1=laws(P); return -(hs(A0,A1,g)-r)
        bb=-9
        for rep in range(reps):
            res=minimize(obj,rng.standard_normal((m+1)*k)*2,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-13})
            bb=max(bb,-res.fun)
        print(f"DIST n={n} k={k} eps0={eps0} eps={epsf:.3f} ref={r:.6f} bestdiff={bb:.3e}",flush=True)
```
