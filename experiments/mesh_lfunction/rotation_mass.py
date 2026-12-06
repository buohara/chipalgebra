"""The plane at the one mass where the counts are built from prime multivectors: c = 4 sqrt 2 (c^2 = 32).
The curve of x + 1/x + y + 1/y = c has a quarter-turn symmetry (j = 287496) only at c^2 = 8 and c^2 = 32
(found from j(c) = (c^4 - 16c^2 + 16)^3 / (c^2 (c^2 - 16)) in PARI); c^2 = 32 is the massive one.
Counts at primes where sqrt 2 exists (p = 1, 7 mod 8): a_p = p - 3 - N_p."""
import sys; sys.path.insert(0,'.')
from meshga import primes
def N(p,c):
    g=[0]*p
    for x in range(1,p): g[(x+pow(x,-1,p))%p]+=1
    return sum(g[u]*g[(c-u)%p] for u in range(p))
for p in primes(5,200):
    if p%8 not in (1,7): continue
    s=next(t for t in range(p) if t*t%p==2)
    for sg in (1,-1):
        c=4*sg*s%p
        ap=p-3-N(p,c)
        if sg==1:
            two=[(a,b) for a in range(0,int(p**.5)+1) for b in range(a,int(p**.5)+1) if a*a+b*b==p]
            print(f"p={p:3d} (mod 8 = {p%8}) a_p for c=+4sqrt2: {ap:+4d}", end="")
        else:
            print(f", c=-4sqrt2: {ap:+4d}   p = a^2+b^2: {two}")

# free energy at this mass against the L-function of the quarter-turn curve y^2 = x^3 - 44x - 112 (conductor 64)
import mpmath as mp
import cypari
from meshga import Constraint, Mesh, bessel_average
pari = cypari.pari
pari.default("realprecision", 50)
mp.mp.dps = 40
c = 4 * mp.sqrt(2)
f = bessel_average(Constraint(Mesh(2), mp.sqrt(c - 4)), "log", dps=40)
L2 = mp.mpf(str(pari("lfun(ellinit([0,0,0,-44,-112]),2)")).replace(" E", "e"))
print("free energy at c = 4 sqrt 2:", mp.nstr(f, 35))
print("16 L(E64, 2) / pi^2        :", mp.nstr(16 * L2 / mp.pi ** 2, 35))
