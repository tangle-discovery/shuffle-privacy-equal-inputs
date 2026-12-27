# src/exact_nonE.py

Run from a directory containing the scripts (opt2.py is imported by several). Python 3 with numpy and scipy; verify_hp also needs mpmath.

```python
"""Exact (rational) check of Theorem 3.1's inequality for one explicit NON-E randomizer.
eps0 = ln 2 (e^eps0 = 2).  Outputs {a,b,c}.
  R(x0) = (2/5, 1/5, 2/5),  R(x1) = (1/5, 2/5, 2/5),  R(y) = (2/5, 2/5, 1/5)
Datasets X_b = (x^b, y, ..., y).  Output of the shuffler = counts of a,b,c (sufficient).
E-condition fails at c: R(y)(c)=1/5 < (R(x0)(c)+R(x1)(c))/(e+1) = 4/15.
Hockey-stick E_g(P||Q)=sum max(P-gQ,0) is piecewise linear in g; the difference of two such
functions is linear between consecutive points of the union of breakpoints, so checking all
breakpoints in [1, e] (plus endpoints) is exhaustive for g>=1; g<1 follows by symmetry
(E_g(P||Q) = 1-g + g E_{1/g}(Q||P) and both sides are symmetric under swapping x0<->x1 / n0<->n1).
Usage: python3 exact_nonE.py NMAX
"""
from fractions import Fraction as F
from math import comb, factorial
import sys
E=F(2)
mu0=[F(2,5),F(1,5),F(2,5)]; mu1=[F(1,5),F(2,5),F(2,5)]; nu=[F(2,5),F(2,5),F(1,5)]
assert all(sum(v)==1 for v in (mu0,mu1,nu))
assert all(r[i]<=E*s[i] for r in (mu0,mu1,nu) for s in (mu0,mu1,nu) for i in range(3))
def shuffled(n):
    A0={};A1={}
    for i in range(n):
        for j in range(n-i):
            k=n-1-i-j
            w=F(factorial(n-1),factorial(i)*factorial(j)*factorial(k))*nu[0]**i*nu[1]**j*nu[2]**k
            for z,d in enumerate([(1,0,0),(0,1,0),(0,0,1)]):
                key=(i+d[0],j+d[1],k+d[2])
                A0[key]=A0.get(key,0)+w*mu0[z]; A1[key]=A1.get(key,0)+w*mu1[z]
    return A0,A1
def reference(n):
    q=1/(E+1); P0={};P1={}
    for c in range(n):
        pc=comb(n-1,c)*(2*q)**c*(1-2*q)**(n-1-c)
        for a in range(c+1):
            pa=pc*F(comb(c,a),2**c)
            for d,pd in ((1,E*q),(0,q)):
                k0=(a+d,c-a+1-d); k1=(a+1-d,c-a+d)
                P0[k0]=P0.get(k0,0)+pa*pd; P1[k1]=P1.get(k1,0)+pa*pd
    return P0,P1
def hs(P,Q,g): return sum(max(P.get(k,0)-g*Q.get(k,0),0) for k in set(P)|set(Q))
def bps(P,Q): return {P[k]/Q[k] for k in P if Q.get(k,0)>0}
worst=None
for n in range(2,int(sys.argv[1])+1):
    A0,A1=shuffled(n); P0,P1=reference(n)
    assert sum(A0.values())==1 and sum(P1.values())==1
    gs={F(1),E}|{g for g in bps(A0,A1)|bps(P0,P1) if 1<=g<=E}
    for g in sorted(gs):
        l=hs(A0,A1,g); r=hs(P0,P1,g); d=l-r
        if worst is None or d>worst[0]: worst=(d,n,g,l,r)
        assert d<=0, ("VIOLATION",n,g,l,r)
    m=max(hs(A0,A1,g)-hs(P0,P1,g) for g in gs if g<E)
    print(f"n={n}: breakpoints={len(gs)}  max over g in [1,e) of LHS-RHS = {float(m):.6g}  (g=1: LHS={float(hs(A0,A1,1)):.6f} RHS={float(hs(P0,P1,1)):.6f})")
print("RESULT: no violation for n=2..%s (exact rational arithmetic)"%sys.argv[1])
```
