"""The free pair on the 4D mesh, by equation.  Run time: about 4 minutes with the default primes.

Equation and source. A pair psi(x, y), x and y on the 4D mesh, each particle hopping with amplitude 1 and no
attraction: on a wave with step factors X_i for the first particle and W_i for the second,
    u_1 + u_2 + u_3 + u_4 + w_1 + w_2 + w_3 + w_4 = E,      u = X + 1/X,  w = W + 1/W.
It is the free field on a mesh of 8 dimensions. Sign and limit: with X = exp(i k) the left side is 16 - k^2 - ...,
so the band is |E| <= 16 and E = 16 is its edge (both particles at rest); a pair binds above it. With the second
particle taken away the equation is the 4D free field of mining/electroweak-vacuum.

Counts. c(u) = number of X with X + 1/X = u, s(u) = c(u) - 1, S_n(M) = the n-fold sum of s over u_1 + .. + u_n = M.
    N_n(M) = S_n(M) + sum_{k<n} C(n,k) (-1)^k q^(n-k-1)                    (number of solutions)
The transform of s is a Kloosterman sum, -(alpha + beta) with alpha beta = q, so its n-th power splits by the
two-row diagrams of the group S_n that permutes the n step factors (Schur and Weyl):
    S_n(M) = 1/q + sum_j f(n,j) q^j T_(n-2j)(M),    f(n,j) = C(n,j) - C(n,j-1),
and t_k = -T_k - 1/q is the sum of the k new numbers of the k-dimensional free field at M.
    n = 4:  1, 3, 2          n = 8:  1, 7, 20, 28, 14.

This script measures (a) the numbers of the 6- and 8-dimensional pieces at E, with one further count as the test,
(b) the count twisted by the exchange of the two particles against the prediction from the characters
1, -1, 4, -4, 6 of the exchange in the five diagrams.
"""
import json
import sys
import time
from math import comb

import numpy as np
import scipy.fft

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402

LD = np.longdouble


def s_powers(F, ns=(2, 4)):
    """S_n(M) for every M of the field, exact, for small n"""
    s = (F.c - 1).astype(LD).reshape(F.shape())
    hat = scipy.fft.fftn(s)
    out = {}
    for n in ns:
        x = scipy.fft.ifftn(hat ** n).real.reshape(-1)
        near = np.rint(x)
        if float(np.max(np.abs(x - near))) > 0.05:
            raise ValueError("transform lost precision")
        out[n] = near.astype(np.int64)
    return out


def dot(F, A, B, e):
    """sum over v of A[v] B[e - v], exact"""
    idx = F.sub(np.full(F.q, e, dtype=np.int64), np.arange(F.q, dtype=np.int64))
    a, b = A.astype(object), B[idx].astype(object)
    return int(np.dot(a, b))


def t_at(F, E):
    """t_2, t_4, t_6, t_8 at E over the field F, and S_8"""
    q, e = F.q, F.num(E)
    S = s_powers(F)
    S2, S4 = int(S[2][e]), int(S[4][e])
    S6, S8 = dot(F, S[4], S[2], e), dot(F, S[4], S[4], e)
    t2 = -S2 - 1
    t4 = -S4 - 3 * q * t2 - 3 - 2 * q
    t6 = -S6 - 5 * q * t4 - 5 - 9 * q * q * t2 - 9 * q - 5 * q * q
    t8 = -S8 - 7 * q * t6 - 7 - 20 * q * q * t4 - 20 * q - 28 * q ** 3 * t2 - 28 * q * q - 14 * q ** 3
    return {"t2": t2, "t4": t4, "t6": t6, "t8": t8, "S8": S8}


def numbers(p, E, kmax):
    sums = {"t2": [], "t4": [], "t6": [], "t8": []}
    for k in range(1, kmax + 1):
        t = t_at(count.Field(p, k), E)
        for name in sums:
            sums[name].append(t[name])
    return sums


def twisted_check(p, E):
    """the count twisted by the exchange: X in the field of p^2 elements with trace(u_1 + .. + u_4) = E, against
    -t8 + q t6 - 4 q^2 t4 + 4 q^3 t2 + 1 - 4q + 4q^2 - 6q^3 (q = p)"""
    F1, F2 = count.Field(p, 1), count.Field(p, 2)
    t = t_at(F1, E)
    S4 = s_powers(F2, ns=(4,))[4]
    v = np.arange(F2.q, dtype=np.int64)
    tr = F2.add(v, F2.pow(v, p))
    direct = int(S4[tr == F1.num(E)].astype(object).sum())
    q = p
    predicted = -t["t8"] + q * t["t6"] - 4 * q * q * t["t4"] + 4 * q ** 3 * t["t2"] + 1 - 4 * q + 4 * q * q - 6 * q ** 3
    return direct, predicted


if __name__ == "__main__":
    out = {"twisted": [], "numbers": {}}
    t0 = time.time()
    # (0) rule 2 of COUNTING.md: the 8-fold count against plain enumeration at p = 5, 7
    ok = n = 0
    for p in (5, 7):
        F = count.Field(p, 1)
        inv = np.array([0] + [pow(x, p - 2, p) for x in range(1, p)], dtype=np.int64)
        S = s_powers(F)
        for E in range(p):
            plain = count.torus_count(lambda *X: sum(x + inv[x] for x in X) - E, p, 8)
            fast = dot(F, S[4], S[4], E) + sum(comb(8, k) * (-1) ** k * p ** (7 - k) for k in range(8))
            n += 1
            ok += plain == fast
    print(f"8-fold count equals plain enumeration at {ok} of {n} pairs (p, E)")
    out["plain_passed"], out["plain_tried"] = ok, n
    # (b) exchange-twisted count
    passed = tried = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        for E in range(1, p):
            d, pr = twisted_check(p, E)
            tried += 1
            passed += d == pr
            out["twisted"].append([p, E, d, pr])
    print(f"exchange-twisted count equals the prediction at {passed} of {tried} pairs (p, E)", round(time.time() - t0), "s")
    out["twisted_passed"], out["twisted_tried"] = passed, tried
    json.dump(out, open(__file__.replace(".py", ".json"), "w"))
    # (a) numbers at primes
    primes = [int(x) for x in sys.argv[1:]] or [11, 13, 17]
    for E in (2, 20):
        for p in primes:
            kmax = 5
            sm = numbers(p, E, kmax)
            res = {}
            for name, d, w in (("t2", 2, 1), ("t4", 4, 3), ("t6", 6, 5), ("t8", 8, 7)):
                cands = count.numbers_at_prime(sm[name], degree=d, weight=w, p=p)
                good = [c for c in cands if c["whole"] and c["sizes"] and c["checks"]]
                res[name] = {"sums": [str(x) for x in sm[name]], "accepted": [{"e": [str(x) for x in c["e"]], "sign": c["sign"], "tested": c["tested"]} for c in good]}
                print(f"E = {E} p = {p} {name}: degree {d}, accepted {len(good)} of {len(cands)} candidates", [(c["sign"], c["tested"], c["e"][:2]) for c in good], round(time.time() - t0), "s", flush=True)
            out["numbers"][f"{E},{p}"] = res
            json.dump(out, open(__file__.replace(".py", ".json"), "w"))
