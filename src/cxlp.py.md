# src/cxlp.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
import numpy as np, math
from scipy.optimize import linprog
worst=-1
for eps0 in np.linspace(0.05,5,60):
    e=math.exp(eps0); q=1/(e+1)
    V=[(1/e,1/e),(1,1/e),(e,1),(e,e),(1,e),(1/e,1)]
    for g in np.linspace(1,e,40):
        vals=[l0-g*l1 for l0,l1 in V]
        for k in np.linspace(1-g*e-0.1,e-g+0.1,80):
            c=[max(v-k,0) for v in vals]
            r=linprog(-np.array(c),A_eq=np.array([[1]*6,[a for a,b in V],[b for a,b in V]]),b_eq=[1,1,1],bounds=(0,None),method='highs')
            lhs=-r.fun; rhs=q*max(e-g-k,0)+q*max(1-g*e-k,0)+(e-1)*q*max(-k,0)
            worst=max(worst,lhs-rhs)
            if lhs-rhs>1e-9: print("FAIL",eps0,g,k,lhs,rhs)
print("worst",worst)
```
