# The rule behind the formula for F0. For each twin P_j(M) = int exp(-M t) I0(2t)^(4-j) K0(2t)^j dt, j = 1..4,
# the number 96 P_j' + 4 P_j at M = 8 is computed and searched against elementary numbers.
# The case j = 0, cut at t = T, is the formula F0 = gamma + 4 ln 2 + (2 pi^2/3) Z0 of partner_test.py.
import mpmath as mp
mp.mp.dps = 45
pi = mp.pi
sI = lambda x: mp.besseli(0, x) * mp.exp(-x)
sK = lambda x: mp.besselk(0, x) * mp.exp(x)
pts = [0, 0.001, 0.05, 0.5, 2, 8, 30, mp.inf]
def twin(j, w):          # int w(t) exp(-8t) I0^(4-j) K0^j, written with the scaled functions
    return mp.quad(lambda t: w(t) * mp.exp(-4 * j * t) * sI(2 * t) ** (4 - j) * sK(2 * t) ** j, pts)
for j in (1, 2, 3, 4):
    P = twin(j, lambda t: 1)
    ell = twin(j, lambda t: 4 - 96 * t)
    print(f"j = {j}: P = {mp.nstr(P, 25)}   96 P' + 4 P = {mp.nstr(ell, 25)}")
    for name, basis in (("1, pi^2, pi^4", [1, pi ** 2, pi ** 4]),
                        ("1, pi^2, pi^4, zeta(3), log 2, pi^2 log 2", [1, pi ** 2, pi ** 4, mp.zeta(3), mp.log(2), pi ** 2 * mp.log(2)])):
        r = mp.pslq([ell] + basis, maxcoeff=10 ** 4, maxsteps=10 ** 5, tol=mp.mpf(10) ** -38)
        print("    against", name, "->", r)
