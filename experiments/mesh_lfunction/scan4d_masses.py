"""4D: is there a mass where the counts of u1 + u2 + u3 + u4 = M become simple (vanish on a class of primes, or split
into two plane turns)? Scans whole M = 9..80 (t_p and the split test, primes < 48) and, commented below, M^2 = 1..1599
(t_p only, primes < 140 where sqrt(M^2) exists). Result: none."""
import sys, math; sys.path.insert(0,'.')
from wzh_lfunction import t, bad, primes
from fractions import Fraction
res=[]
for M in range(9,81):
    good=[p for p in primes(5,48) if p not in bad(M)]
    zeros=0; split=0; rows=[]
    for p in good:
        t1=t(p,1,M); t2=t(p,2,M); e=(t1*t1-t2)//2
        D=t1*t1-4*(e-2*p**3)
        sq = D>=0 and math.isqrt(D)**2==D
        zeros+= (t1==0); split+=sq
        rows.append((p,t1))
    res.append((M,len(good),zeros,split,rows[:5]))
    print(f"M={M:2d}  primes {len(good):2d}  t_p=0 at {zeros:2d}  splits at {split:2d}   first (p,t_p): {rows[:5]}", flush=True)
# import sys, math; sys.path.insert(0,'.')
# from wzh_lfunction import t, primes
# P=primes(7,140)
# hits=[]
# for n in range(1,1600):
#     r=math.isqrt(n)
#     if r*r==n: continue
#     rows=[]
#     for p in P:
#         if (2*n*(n-16)*(n-64))%p==0: continue
#         roots=[s for s in range(p) if s*s%p==n%p]
#         if not roots: continue
#         rows.append((p,t(p,1,roots[0])))
#     z=sum(1 for _,v in rows if v==0)
#     if z>=3 or (len(rows) and z/len(rows)>0.25):
#         print(f"M^2={n}: primes {len(rows)}, t_p=0 at {z}: {[p for p,v in rows if v==0]}", flush=True)
# print("done")
