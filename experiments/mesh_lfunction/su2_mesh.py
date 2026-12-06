"""An SU(2) gauge field on the four-dimensional mesh, counted modulo p, and the rotation at each prime.

A. Turns R1 = (1+i)/sqrt 2, R2 = (1+j)/sqrt 2, R3 = (1+k)/sqrt 2 on the three space directions,
   none on the fourth. With ga.py: two coboundary steps from a vertex to a face leave the
   commutator of the two turns (a quarter turn in the third plane; zero for planes with direction 4).
   Vertex field, fourth-direction weight 1/sqrt 2:  K sqrt 2 = s - (i d1 + j d2 + k d3),
       s = M - u1 - u2 - u3 - u4,  d = X - 1/X,   equation  s^2 + u1^2 + u2^2 + u3^2 = 12  (M = 8 massless).
B. Counts modulo p in 3 (no fourth direction, M = 6) and 4 dimensions. At a solution K is s (1 - n)
   with n = (i d1 + j d2 + k d3)/s, n^2 = 1: every solution carries a direction n on the sphere
   n1^2 + n2^2 + n3^2 = -1 modulo p (p^2 + p points). The count is a function on that sphere.
C. The rotation at each prime for the curve u + v = 5: a_p = 2 sqrt p cos(theta_p), so the factor
   1 - a_p T + p T^2 is the norm of 1 - sqrt p R_p T with R_p a rotor of angle theta_p. Statistics of
   theta_p against SU(2). The SO(3) form (rotor acting on vectors) is the symmetric-square L-function;
   L(Sym^2, 2) N / (pi w1 |w2|) = 1 (u + v = 5) and 4 (u + v = 8), w1, w2 the periods.
"""
import collections
import math

import numpy as np
import sympy as sp

import ga

print("A. turns on the 4D mesh")

# --- A. SU(2) turns on the 4D mesh: flux of flux = commutators
qi=sp.Matrix([[sp.I,0],[0,-sp.I]]); qj=sp.Matrix([[0,1],[-1,0]]); qk=qi*qj; I2=sp.eye(2); r2=sp.sqrt(2)
R=[(I2+qi)/r2,(I2+qj)/r2,(I2+qk)/r2,I2]
Xs=sp.symbols("X1:5")
cob=sum((sp.kronecker_product(ga.wedge(4,i),Xs[i]*R[i]-I2) for i in range(4)),sp.zeros(32))
two=cob*cob
def block(M,a,b): return M[2*a:2*a+2,2*b:2*b+2]
for (a,b) in ((0,1),(0,2),(1,2),(0,3)):
    face=(1<<a)|(1<<b)
    blk=sp.simplify(block(two,face,0)/(Xs[a]*Xs[b]))
    comm=sp.simplify(R[a]*R[b]-R[b]*R[a])
    print("plane",a+1,b+1,"vertex->face =",sp.simplify(blk-comm)==sp.zeros(2) or sp.simplify(blk+comm)==sp.zeros(2),"; commutator =", "0" if comm==sp.zeros(2) else ("k" if comm in (qk,-qk) else "j" if comm in (qj,-qj) else "i" if comm in (qi,-qi) else comm))
# vertex equation: hop weights 1 in space, 1/sqrt2 in 4th direction
X1,X2,X3,X4,M=sp.symbols("X1 X2 X3 X4 M")
u=[x+1/x for x in (X1,X2,X3,X4)]
K=(M/r2)*I2-sum((x*R[i]+(x*R[i]).inv() for i,x in enumerate((X1,X2,X3))),sp.zeros(2))-u[3]/r2*I2
norm=(M-sum(u))**2+u[0]**2+u[1]**2+u[2]**2-12
print("det K = norm/2:",sp.simplify(K.det()-norm/2)==0)

print("B. counts and directions")
def primes(a,b): return [p for p in range(a,b) if all(p%q for q in range(2,int(p**.5)+1))]
def run(p,M,dim):
    inv=np.array([0]+[pow(x,-1,p) for x in range(1,p)])
    X=np.arange(1,p); u=(X+inv[X])%p; d=(X-inv[X])%p
    sq=collections.defaultdict(list)
    for s in range(p): sq[s*s%p].append(s)
    cu=np.zeros(p,dtype=np.int64)
    for x in u: cu[x]+=1
    U1,U2,U3=np.meshgrid(u,u,u,indexing="ij"); D1,D2,D3=np.meshgrid(d,d,d,indexing="ij")
    rhs=(12-U1*U1-U2*U2-U3*U3)%p; tot=(U1+U2+U3)%p
    N=0; dirs=collections.Counter(); nulls=0
    for r,ss in sq.items():
        mask=(rhs==r)
        if not mask.any(): continue
        for s in ss:
            if dim==3:
                m=mask&(((M-tot)%p)==s); w=np.ones(m.sum(),dtype=np.int64)
            else:
                m=mask; w=cu[(M-tot[m]-s)%p]
            N+=int(w.sum())
            if s==0: nulls+=int(w.sum()); continue
            si=pow(s,-1,p)
            n1=(D1[m]*si)%p; n2=(D2[m]*si)%p; n3=(D3[m]*si)%p
            key=(n1*p+n2)*p+n3
            np.add.at(acc,key,w)
    return N,nulls
for dim,M in ((3,6),(4,8)):
    print("dim",dim,"M",M)
    for p in primes(5,32):
        acc=np.zeros(p**3,dtype=np.int64)
        N,nulls=run(p,M,dim)
        hit=acc[acc>0]
        # sphere points n^2 = -1
        print(f"  p={p:2d} N={N:8d}  N-p^{dim-1}={N-p**(dim-1):7d}  null(s=0)={nulls:6d}  directions hit={len(hit):5d} of {p*p+p}  multiplicity min/mean/max={hit.min()}/{hit.mean():.2f}/{hit.max()}")

print("C. the rotation at each prime")
import cypari
pari=cypari.pari; pari.allocatemem(10**9); pari.default("realprecision",30)
def primes_upto(n):
    s=bytearray([1])*(n+1); s[0:2]=b"\0\0"
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
E=pari("ellinit([0,17,0,16,0])")     # u+v=5
P=[p for p in primes_upto(50000) if p not in (2,3,5)]
x=[int(pari.ellap(E,p))/(2*math.sqrt(p)) for p in P]     # cos(theta_p)
print("primes:",len(P)," mean cos^2 theta:",sum(t*t for t in x)/len(x)," (SU(2): 1/4)   mean cos^4:",sum(t**4 for t in x)/len(x)," (SU(2): 1/8)")
for p in (7,11,13,17,19):
    a=int(pari.ellap(E,p)); th=math.acos(a/(2*math.sqrt(p)))
    print(f"   p={p}: a_p={a:3d}  rotor angle theta_p = {math.degrees(th):7.2f} deg;  1 - a_p T + p T^2 = norm(1 - sqrt(p) R_p T), R_p = cos + B sin")
pari("E=ellminimalmodel(ellinit([0,17,0,16,0]))")
import mpmath as mp
mp.mp.dps = 25
for cf, name in (("[0,17,0,16,0]", "u+v=5"), ("[0,56,0,16,0]", "u+v=8")):
    pari(f"E=ellminimalmodel(ellinit({cf}))")
    N = int(pari("ellglobalred(E)[1]"))
    w1 = mp.mpf(str(pari("real(E.omega[1])"))); w2 = abs(mp.mpf(str(pari("imag(E.omega[2])"))))
    L2 = mp.mpf(str(pari("lfun(lfunsympow(E,2),2)")))
    print(name, "conductor", N, " L(Sym2,2) =", mp.nstr(L2, 15), "  L(Sym2,2) N / (pi w1 |w2|) =", mp.nstr(L2 * N / (mp.pi * w1 * w2), 12))
