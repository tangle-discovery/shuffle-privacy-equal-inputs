# src/opt2.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
# n=2, adaptive randomizers, k outputs. inputs: x0 (idx0), x1 (idx1), y (idx2)
import numpy as np, math, sys
from scipy.optimize import linprog
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def ref(n,e):
    q=1/(e+1); P0={};P1={}
    for c in range(n):
        pc=math.comb(n-1,c)*(2*q)**c*(1-2*q)**(n-1-c)
        for a in range(c+1):
            pa=pc*math.comb(c,a)/2**c
            for d,pd in ((1,e*q),(0,q)):
                k0=(a+d,c-a+1-d); k1=(a+1-d,c-a+d)
                P0[k0]=P0.get(k0,0)+pa*pd; P1[k1]=P1.get(k1,0)+pa*pd
    keys=set(P0)|set(P1)
    return np.array([P0.get(k,0) for k in keys]),np.array([P1.get(k,0) for k in keys])
def hs(P,Q,g): return np.maximum(P-g*Q,0).sum()
def lp_dist(c, e, k):
    # maximize sum_{x,z} c[x,z] * R[x,z], R rows are distributions over k, eps-DP between all 3 rows
    nv=3*k; A=[];b=[]
    for z in range(k):
        for x in range(3):
            for xp in range(3):
                if x!=xp:
                    row=np.zeros(nv); row[x*k+z]=1; row[xp*k+z]=-e; A.append(row); b.append(0)
    Aeq=np.zeros((3,nv))
    for x in range(3): Aeq[x,x*k:(x+1)*k]=1
    r=linprog(-c.ravel(),A_ub=np.array(A),b_ub=b,A_eq=Aeq,b_eq=np.ones(3),bounds=(0,1),method='highs')
    return r.x.reshape(3,k)
def randR(e,k):
    while True:
        R=rng.random((3,k))**3; R/=R.sum(1,keepdims=True)
        if all(R[i,z]<=e*R[j,z]+1e-12 for i in range(3) for j in range(3) for z in range(k)): return R
def run(eps0,g,k,iters=60):
    e=math.exp(eps0)
    # start from LP of random objective to get vertex
    R1=lp_dist(rng.standard_normal((3,k)),e,k); R2=[lp_dist(rng.standard_normal((3,k)),e,k) for _ in range(k)]
    best=-1
    for it in range(iters):
        # A_b[z1,z2]
        A=[0.5*(np.outer(R1[b],np.ones(k))*np.array([R2[z][2] for z in range(k)]) + np.outer(R1[2],np.ones(k))*np.array([R2[z][b] for z in range(k)])) for b in (0,1)]
        S=(A[0]-g*A[1]>0)
        val=hs(A[0],A[1],g)
        if val<=best+1e-13: break
        best=val
        w=S.astype(float)
        # update R1: coefficient for R1[x,z1]
        c=np.zeros((3,k))
        for z1 in range(k):
            c[0,z1]=0.5*(w[z1]*R2[z1][2]).sum()
            c[1,z1]=-g*0.5*(w[z1]*R2[z1][2]).sum()
            c[2,z1]=0.5*(w[z1]*(R2[z1][0]-g*R2[z1][1])).sum()
        R1=lp_dist(c,e,k)
        for z1 in range(k):
            c=np.zeros((3,k))
            c[2]=0.5*R1[0,z1]*w[z1]-g*0.5*R1[1,z1]*w[z1]
            c[0]=0.5*R1[2,z1]*w[z1]; c[1]=-g*0.5*R1[2,z1]*w[z1]
            R2[z1]=lp_dist(c,e,k)
    return best,R1,R2
if __name__=="__main__":
    out=[]
    for eps0 in [0.5,1.0,2.0,3.0]:
        e=math.exp(eps0); P0,P1=ref(2,e)
        for epsf in np.linspace(0,eps0,9):
            g=math.exp(epsf); r=hs(P0,P1,g); bb=-1
            for k in (2,3,4):
                for rep in range(30):
                    v,R1,R2=run(eps0,g,k)
                    if v>bb: bb=v; arg=(k,R1,R2)
            print(f"eps0={eps0} eps={epsf:.3f} ref={r:.6f} best={bb:.6f} diff={bb-r:.2e}",flush=True)
```
