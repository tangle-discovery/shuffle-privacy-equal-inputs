# src/optad.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
import numpy as np, math, sys, itertools
from scipy.optimize import linprog
from opt2 import ref, hs
seed=int(sys.argv[1]); n=int(sys.argv[2]); pattern=sys.argv[3]; ks=[int(x) for x in sys.argv[4].split(',')]
rng=np.random.default_rng(seed)
others=[2]*(n-1) if pattern=='same' else list(range(2,n+1))
m=max(others)+1
perms=list(itertools.permutations(range(n)))
def lp_dist(c,e,k):
    nv=m*k; A=[];b=[]
    for z in range(k):
        for x in range(m):
            for xp in range(m):
                if x!=xp:
                    row=np.zeros(nv); row[x*k+z]=1; row[xp*k+z]=-e; A.append(row); b.append(0)
    Aeq=np.zeros((m,nv))
    for x in range(m): Aeq[x,x*k:(x+1)*k]=1
    r=linprog(-c.ravel(),A_ub=np.array(A),b_ub=b,A_eq=Aeq,b_eq=np.ones(m),bounds=(0,1),method='highs')
    return r.x.reshape(m,k)
def dist(R,b,k):
    X=[b]+others; A=np.zeros((k,)*n)
    for zs in itertools.product(range(k),repeat=n):
        s=0
        for pi in perms:
            pr=1
            for t in range(n): pr*=R[zs[:t]][X[pi[t]],zs[t]]
            s+=pr
        A[zs]=s/len(perms)
    return A
def run(e,g,k,iters=60):
    R={h:lp_dist(rng.standard_normal((m,k)),e,k) for t in range(n) for h in itertools.product(range(k),repeat=t)}
    best=-1
    for it in range(iters):
        A0,A1=dist(R,0,k),dist(R,1,k); W=(A0-g*A1>0); val=hs(A0,A1,g)
        if val<=best+1e-13: break
        best=val
        for h in list(R):
            t=len(h); c=np.zeros((m,k))
            for b,coef in ((0,1.0),(1,-g)):
                X=[b]+others
                for zs in itertools.product(range(k),repeat=n):
                    if zs[:t]!=h or not W[zs]: continue
                    for pi in perms:
                        pr=coef/len(perms)
                        for s in range(n):
                            if s!=t: pr*=R[zs[:s]][X[pi[s]],zs[s]]
                        c[X[pi[t]],zs[t]]+=pr
            R[h]=lp_dist(c,e,k)
    return best
for eps0 in [0.5,1.0,2.0]:
    e=math.exp(eps0); P0,P1=ref(n,e)
    for epsf in np.linspace(0,eps0,6)[:-1]:
        g=math.exp(epsf); r=hs(P0,P1,g); bb=-1
        for k in ks:
            for rep in range(12):
                bb=max(bb,run(e,g,k))
        print(f"ADAPT n={n} {pattern} ks={ks} eps0={eps0} eps={epsf:.3f} ref={r:.6f} best={bb:.6f} diff={bb-r:.2e}",flush=True)
```
