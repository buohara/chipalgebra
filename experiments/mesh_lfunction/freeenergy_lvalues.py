"""Massive 4D field: free energy f(M) against L(4), L(3), L(E_M, 2 or 3), zeta(3), logs (single quantities)."""
import sys, itertools
import mpmath as mp, cypari
import periods4d as P
from math import comb
pari = cypari.pari; pari.allocatemem(4*10**9); pari.default("realprecision", 50)
domb = lambda n: sum(comb(n,k)**2*comb(2*k,k)*comb(2*n-2*k,n-k) for k in range(n+1))
W = [comb(2*n,n)*domb(n) for n in range(400)]
for name in sys.argv[1:]:
    M, eps = P.build_L(name, pari)
    mp.mp.dps = 50
    g = lambda s: mp.mpf(str(pari(s)).replace(" E","e"))
    f = mp.log(M) - sum(W[n]/(2*n*mp.mpf(M)**(2*n)) for n in range(1,400))
    pari(f"E=ellinit([0,{M*M-8},0,16,0]); LE=lfuncreate(E)")
    vals = {"L(4)/pi^4": g("lfun(L,4)")/mp.pi**4, "L(3)/pi^2": g("lfun(L,3)")/mp.pi**2,
            "L(E,3)/pi^2": g("lfun(LE,3)")/mp.pi**2, "L(E,2)/pi^2": g("lfun(LE,2)")/mp.pi**2,
            "zeta(3)/pi^2": mp.zeta(3)/mp.pi**2, "log 2": mp.log(2), "log 3": mp.log(3), "log 5": mp.log(5), "log 7": mp.log(7)}
    print(name, "M =", M, " conductor of E:", pari("ellglobalred(E)[1]"), " f =", mp.nstr(f, 25))
    mp.mp.dps = 22 if name != "Higgs" else 45
    tol = mp.mpf(10)**(-18 if name != "Higgs" else -38)
    names = list(vals); found = 0
    for r in range(1, 5):
        for combo in itertools.combinations(names, r):
            rel = mp.pslq([f] + [vals[c] for c in combo], maxcoeff=5000, maxsteps=10**5, tol=tol)
            if rel and rel[0]:
                print("   ", rel, ["f"] + list(combo)); found += 1
    print("   relations:", found, flush=True)
