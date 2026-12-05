"""e- e+ -> mu- mu+ at tree level, spin-summed, computed in spacetime algebra with exact arithmetic
and compared with the textbook formula
  (1/4) sum |M|^2 = (8 e^4 / q^4) [ (p.k)(p'.k') + (p.k')(p'.k) + M^2 p.p' + m^2 k.k' + 2 m^2 M^2 ].
A Dirac trace is 4 x (scalar part) of the same product of spacetime vectors."""
import random, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from fractions import Fraction
from sta import *
random.seed(1)

def lhs(p, pp, k, kp, m, M, mod=None):
    P, PP, K, KP = map(vec, (p, pp, k, kp))
    tot = 0
    for mu in range(4):
        for nu in range(4):
            Le = 4 * scalar(prod(add(PP, {0: m}, -1, mod), gam_up(mu), add(P, {0: m}, 1, mod), gam_up(nu), mod=mod))
            Lm = 4 * scalar(prod(add(K, {0: M}, 1, mod), gam(mu), add(KP, {0: M}, -1, mod), gam(nu), mod=mod))
            tot += Le * Lm
    return tot * (Fraction(1, 4) if mod is None else pow(4, -1, mod))

def rhs(p, pp, k, kp, m, M):
    return 8 * (dot(p, k) * dot(pp, kp) + dot(p, kp) * dot(pp, k) + M * M * dot(p, pp) + m * m * dot(k, kp) + 2 * m * m * M * M)

for _ in range(5):                                             # exact rationals
    R = lambda: Fraction(random.randint(-9, 9), random.randint(1, 9))
    p, pp, k, kp = ([R() for _ in range(4)] for _ in range(4)); m, M = R(), R()
    assert lhs(p, pp, k, kp, m, M) == rhs(p, pp, k, kp, m, M)
for P in (10007, 2**31 - 1):                                   # the same identity in F_p
    for _ in range(5):
        R = lambda: random.randrange(P)
        p, pp, k, kp = ([R() for _ in range(4)] for _ in range(4)); m, M = R(), R()
        assert lhs(p, pp, k, kp, m, M, mod=P) % P == rhs(p, pp, k, kp, m, M) % P
print("tree level e-e+ -> mu-mu+: STA product reproduces the textbook spin sum exactly (rationals and mod p)")
