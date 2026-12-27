# src/optn.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
# general n, non-adaptive position-dependent randomizers R_t over m input symbols, k outputs.
# dataset X_b = (b, others) with others a list of symbol indices >=2.
import numpy as np, math, sys, itertools
from scipy.optimize import linprog
from opt2 import ref, hs
seed=int(sys.argv[1]); n=int(sys.argv[2]); pattern=sys.argv[3]  # 'same' or 'distinct'
KS=[int(x) for x in sys.argv[4].split(",")] if len(sys.argv)>4 else [2,3]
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
def dist(Rs,b):
    X=[b]+others
    out=0
    for pi in perms:
        T=np.ones(())
        for t in range(n): T=np.multiply.outer(T,Rs[t][X[pi[t]]])
        out=out+T
    return out/len(perms)
def run(e,g,k,iters=80):
    Rs=[lp_dist(rng.standard_normal((m,k)),e,k) for _ in range(n)]
    best=-1
    for it in range(iters):
        A0,A1=dist(Rs,0),dist(Rs,1); W=(A0-g*A1>0).astype(float); val=hs(A0,A1,g)
        if val<=best+1e-13: break
        best=val
        for t in range(n):
            c=np.zeros((m,k))
            for b,coef in ((0,1.0),(1,-g)):
                X=[b]+others
                for pi in perms:
                    T=W
                    # contract all axes except t
                    for s in reversed(range(n)):
                        if s==t: continue
                    # build via einsum
                    ops=[];subs=[]
                    letters='abcdefgh'[:n]
                    expr_in=[letters]
                    arrs=[W]
                    for s in range(n):
                        if s!=t: expr_in.append(letters[s]); arrs.append(Rs[s][X[pi[s]]])
                    v=np.einsum(','.join(expr_in)+'->'+letters[t],*arrs)
                    c[X[pi[t]]]+=coef*v/len(perms)
            Rs[t]=lp_dist(c,e,k)
    return best,Rs
for eps0 in [0.5,1.0,2.0]:
    e=math.exp(eps0); P0,P1=ref(n,e)
    for epsf in np.linspace(0,eps0,6)[:-1]:
        g=math.exp(epsf); r=hs(P0,P1,g); bb=-1
        for k in KS:
            for rep in range(15):
                v,Rs=run(e,g,k)
                if v>bb: bb=v
        print(f"n={n} {pattern} eps0={eps0} eps={epsf:.3f} ref={r:.6f} best={bb:.6f} diff={bb-r:.2e}",flush=True)
```
