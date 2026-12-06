"""Tilted refinement on the plane: lambda = a + b e12 (a^2 + b^2 = p) acting on patterns modulo p by
(x, y) -> (x^a y^-b, x^b y^a). Counts solutions it keeps (maps to solutions) and fixes. Result: no structure;
unlike straight refinement (x -> x^p, which respects addition mod p), the tilted map does not preserve the constraint."""
import sys; sys.path.insert(0,'.')
import numpy as np
from meshga import *
import cypari; pari=cypari.pari
def sols(con,p):
    X,Xi=all_patterns(2,p); K=con.K(X,Xi,p); null=con.mesh.size-rank_mod(K,p)
    return {tuple(x) for x,nl in zip(X.tolist(),null) if nl>0}
def refine(x,y,a,b,p):   # x^lambda for lambda = a + b e12: step e1 -> a e1 + b e2, e2 -> -b e1 + a e2
    e=lambda z,n: pow(z, n%(p-1), p)
    return (e(x,a)*e(y,-b)%p, e(x,b)*e(y,a)%p)
pari("E5=ellinit(ellfromeqn(x^2*y + y + x*y^2 + x - 5*x*y))")
for kind in ("scalar","volume"):
    con=Constraint(Mesh(2),1,kind)
    print(kind)
    for p in (5,13,17,29,37,41):
        S=sols(con,p)
        r=int(p**.5)+1
        out=[]
        for a in range(0,r+1):
            for b in range(1,r+1):
                if a*a+b*b==p:
                    for (aa,bb) in ((a,b),(a,-b)):
                        img={refine(x,y,aa,bb,p) for x,y in S}
                        keep=sum(1 for x,y in S if refine(x,y,aa,bb,p) in S)
                        fixed=sum(1 for x,y in S if refine(x,y,aa,bb,p)==(x,y))
                        out.append(f"{aa}{bb:+d}e12: kept {keep}, fixed {fixed}")
        print(f"  p={p:2d} N={len(S):3d} a_p={int(pari(f'ellap(E5,{p})')):+d} |", "; ".join(out))
