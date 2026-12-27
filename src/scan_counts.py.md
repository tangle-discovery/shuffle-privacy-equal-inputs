# src/scan_counts.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
# non-adaptive identical randomizer, X_b=(x^b, y,...,y). Output law = counts over k categories.
# A_b = sum_j mu_b[j] * Mult(n-1, nu) shifted by e_j.  Exact-ish float; maximize E_g(A0||A1)-E_g(P0||P1).
import numpy as np, math, sys, itertools
from scipy.optimize import minimize
from opt2 import ref, hs
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); k=int(sys.argv[3])
comps=[c for c in itertools.product(range(n),repeat=k) if sum(c)==n-1]
idx={c:i for i,c in enumerate(comps)}
outs=[c for c in itertools.product(range(n+1),repeat=k) if sum(c)==n]; oidx={c:i for i,c in enumerate(outs)}
logf=np.array([math.lgamma(n)-sum(math.lgamma(x+1) for x in c) for c in comps])
C=np.array(comps)
shift=np.array([[oidx[tuple(np.array(c)+np.eye(k,dtype=int)[j])] for j in range(k)] for c in comps])
def laws(mu0,mu1,nu):
    w=np.exp(logf+C@np.log(np.maximum(nu,1e-300)))
    A0=np.zeros(len(outs));A1=np.zeros(len(outs))
    for j in range(k):
        np.add.at(A0,shift[:,j],w*mu0[j]); np.add.at(A1,shift[:,j],w*mu1[j])
    return A0,A1
def param(th,e):
    # log-probs in box [-eps/2, eps/2] around common base -> DP guaranteed via sigmoid
    th=th.reshape(4,k); base=th[0]; L=[]
    for r in range(3):
        L.append(base+ math.log(e)*(1/(1+np.exp(-th[r+1]))-0.5))
    P=[np.exp(l) for l in L]
    # normalize each row; DP may break by normalization constants -> project: check and penalize
    P=[p/p.sum() for p in P]
    return P
def isdp(P,e):
    return all((P[i]<=e*P[j]).all() for i in range(3) for j in range(3))
best=(-1,None)
for eps0 in [0.5,1.0,2.0,3.0]:
    e=math.exp(eps0); R0,R1=ref(n,e)
    for epsf in [0.0,0.25*eps0,0.5*eps0,0.75*eps0]:
        g=math.exp(epsf); r=hs(R0,R1,g)
        def obj(th):
            P=param(th,e)
            if not isdp(P,e): return 1.0
            A0,A1=laws(*P); return -(hs(A0,A1,g)-r)
        bb=-9
        for rep in range(int(sys.argv[4])):
            th0=rng.standard_normal(4*k)*2
            res=minimize(obj,th0,method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-10,'fatol':1e-13})
            bb=max(bb,-res.fun)
        print(f"n={n} k={k} eps0={eps0} eps={epsf:.3f} ref={r:.6f} bestdiff={bb:.3e}",flush=True)
```
