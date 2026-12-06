"""Prime refinement on models with interactions: what carries over, and what does not yet.

(a) Ising model, series in its own variable t = tanh K. With S(t) = sum_n w_n z(t)^n, z = 1/k =
    t(1-t^2)/(1+t^2)^2 (w_n = closed walks), the quotient Q = S(t)/S(t^p) modulo p is a rational
    function of t, and its value at t0 is a_p of the curve u + v = k(t0). (Cutting S at order p in t
    does not give a_p; cutting in 1/k does.)
(b) Digits: Z on a mesh p^k L long equals Z on the mesh p^(k-1) L long with y -> y^p, modulo p^k,
    for the three-value model on strips and the 3D Ising model on slabs (neither is solved).
(c) The Ising model's loop series E(t) = sum m g_m t^m = 4t^4 + 12t^6 + 36t^8 + ..., which needs no
    knowledge of the solution: E(t)/E(t^p) modulo p shows no short recurrence (not rational). S and E
    differ by rational functions that come from the solution, so the test in (a) is not yet a test
    that can be applied blind to an unsolved model.
"""
import itertools
from fractions import Fraction

import numpy as np
from math import comb
ORD=170
def mul(a,b):
    out=[0]*(ORD+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>ORD: break
                out[i+j]+=x*y
    return out
# z = t(1-t^2)/(1+t^2)^2 as integer series
inv=[0]*(ORD+1)   # 1/(1+t^2)^2 = sum (-1)^m (m+1) t^(2m)
for m in range(ORD//2+1): inv[2*m]=(-1)**m*(m+1)
num=[0]*(ORD+1); num[1]=1; num[3]=-1
z=mul(num,inv)
S=[0]*(ORD+1); S[0]=1; zp=[0]*(ORD+1); zp[0]=1
for n in range(1,ORD+1):
    zp=mul(zp,z)
    if n%2==0:
        w=comb(n,n//2)**2
        for i in range(ORD+1): S[i]+=w*zp[i]
def ap(p,k0):
    iv=[0]+[pow(x,-1,p) for x in range(1,p)]
    c=[0]*p
    for x in range(1,p): c[(x+iv[x])%p]+=1
    return p-3-sum(c[u]*c[(k0-u)%p] for u in range(p))
print("(a) Ising, Q = S(t)/S(t^p) mod p")
for p in (3,5,7,11):
    N=ORD
    s=[c%p for c in S]
    sp_=[0]*(N+1)
    for i in range(N//p+1): sp_[i*p]=s[i]
    # series inverse of sp_ mod p
    inv_=[0]*(N+1); inv_[0]=1
    for n in range(1,N+1):
        inv_[n]=(-sum(sp_[j]*inv_[n-j] for j in range(1,n+1)))%p
    Q=[sum(s[j]*inv_[n-j] for j in range(n+1))%p for n in range(N+1)]
    # multiply by (1+t^2)^(2(p-1))
    D=[0]*(N+1)
    from math import comb
    for m in range(2*(p-1)+1): D[2*m]=comb(2*(p-1),m)%p
    R=[sum(D[j]*Q[n-j] for j in range(n+1))%p for n in range(N+1)]
    deg=max(i for i,c in enumerate(R[:N-10]) if c)
    poly=all(c==0 for c in R[4*(p-1)+1:N-10])
    ok=[]
    for t0 in range(1,p):
        den=(t0*(1-t0*t0))%p
        if den==0 or (1+t0*t0)%p==0: continue
        k0=((1+t0*t0)**2*pow(den,-1,p))%p
        val=(sum(R[i]*pow(t0,i,p) for i in range(4*(p-1)+1))*pow(pow(1+t0*t0,2*(p-1),p),-1,p))%p
        ok.append(val==ap(p,k0)%p)
    print(f"   p = {p}: (1+t^2)^(2p-2) Q is a polynomial of degree <= 4(p-1): {poly};  its value at t0 equals a_p(t0): {all(ok)} ({len(ok)} points)")

print("(b) digits, three-value model on strips and the 3D Ising model on slabs")
B=1<<400
def transfer(q,shape):
    n=int(np.prod(shape)); idx=np.arange(n).reshape(shape)
    states=list(itertools.product(range(q),repeat=n))
    def inlayer(a):
        e=0
        for ax in range(len(shape)):
            if shape[ax]==1: e+=n; continue
            nb=np.roll(idx,-1,axis=ax).reshape(-1)
            if shape[ax]==2: e+=2*sum(a[i]==a[nb[i]] for i in range(n))//1 if False else sum(a[i]==a[nb[i]] for i in range(n))
            else: e+=sum(a[i]==a[nb[i]] for i in range(n))
        return e
    T=np.empty((len(states),len(states)),dtype=object)
    for i,a in enumerate(states):
        r=inlayer(a)
        for j,b in enumerate(states): T[i,j]=B**(r+sum(x==y for x,y in zip(a,b)))
    return T
def coeffs(zv):
    out=[]
    while zv: out.append(zv%B); zv//=B
    return out
def Z(T,L):
    P=T
    for _ in range(L-1): P=P.dot(T)
    return coeffs(int(np.trace(P)))
def check(T,L,p,k):
    big,small=Z(T,L*p**k),Z(T,L*p**(k-1))
    return all((c-(small[d//p] if d%p==0 and d//p<len(small) else 0))%p**k==0 for d,c in enumerate(big))
for name,q,shape in (("three values, strip 2 round",3,(2,)),("three values, strip 3 round",3,(3,)),("3D Ising, slab 2 x 2",2,(2,2)),("3D Ising, slab 2 x 3",2,(2,3))):
    T=transfer(q,shape)
    res=[f"p={p},k={k},L={L}: {check(T,L,p,k)}" for p,k,L in ((2,1,1),(2,2,1),(2,3,1),(3,1,1),(3,2,1),(3,1,2),(5,1,1),(2,2,3))]
    print("   "+name+": "+"  ".join(res))
# Phi = log(1+t^2) - (1/2) sum w_n z^n/n ; E = t Phi'
Phi=[Fraction(0)]*(ORD+1)
for m in range(1,ORD//2+1): Phi[2*m]+=Fraction((-1)**(m+1),m)
zp=[0]*(ORD+1); zp[0]=1
for n in range(1,ORD+1):
    zp=mul(zp,z)
    if n%2==0:
        w=Fraction(comb(n,n//2)**2,2*n)
        for i in range(ORD+1): Phi[i]-=w*zp[i]
E=[i*Phi[i] for i in range(ORD+1)]
assert all(e.denominator==1 for e in E); E=[int(e) for e in E]
print("E:",E[:16])
def bm(s,p):
    C=[1];Bp=[1];L=0;m=1;b=1
    for n in range(len(s)):
        d=sum(C[i]*s[n-i] for i in range(min(L,len(C)-1)+1))%p
        if d==0: m+=1; continue
        T=C[:]; coef=d*pow(b,-1,p)%p
        C=C+[0]*(len(Bp)+m-len(C))
        for i,x in enumerate(Bp): C[i+m]=(C[i+m]-coef*x)%p
        if 2*L<=n: L=n+1-L; Bp=T; b=d; m=1
        else: m+=1
    return L
def quotient(A,p,N):
    v=next(i for i,c in enumerate(A) if c%p)          # valuation
    a=[c%p for c in A[v:]]; n=len(a)
    ap_=[0]*n
    for i in range(n//p+1):
        if i*p<n: ap_[i*p]=a[i]
    inv_=[0]*n; i0=pow(ap_[0],-1,p); inv_[0]=i0
    for k in range(1,n): inv_[k]=(-i0*sum(ap_[j]*inv_[k-j] for j in range(1,k+1)))%p
    return [sum(a[j]*inv_[k-j] for j in range(k+1))%p for k in range(n)]
for p in (3,5,7,11):
    for name,A in (("S (uses the solution)",S),("E (loop series)",E)):
        Q=quotient(A,p,ORD); n=len(Q)
        L=bm(Q,p)
        print(f"   p = {p}, {name}: quotient to {n} terms, shortest recurrence has length {L}  ->  {'rational' if L<n//2-5 else 'no recurrence found'}")
