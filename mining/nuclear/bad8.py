"""Bad pairs (p, E) of the 6- and 8-dimensional pieces: predicted from the special values, then found.
Run time: about 2 minutes.

Prediction (conductor part): the n numbers of the n-dimensional free field at E drop at p exactly when E meets a
special value 2(n - 2i) modulo p: E = 0, +-4, +-8, +-12 for n = 6, and also +-16 for n = 8. Found: the pair (p, E) is
called good when the mirrored fit of degree n is whole, has roots of the right size and reproduces the further
counts (5 counts; 2 further for n = 6, 1 further for n = 8).
"""
import json
import sys
import time

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from pair_free import s_powers, dot                              # noqa: E402

if __name__ == "__main__":
    t0 = time.time()
    out = {}
    agree = {6: [0, 0], 8: [0, 0]}
    for p in (11, 13, 17):
        sums = {E: {6: [], 8: []} for E in range(p)}
        for k in range(1, 6):
            F = count.Field(p, k)
            q = F.q
            S = s_powers(F)
            for E in range(p):
                e = F.num(E)
                S2, S4 = int(S[2][e]), int(S[4][e])
                S6, S8 = dot(F, S[4], S[2], e), dot(F, S[4], S[4], e)
                t2 = -S2 - 1
                t4 = -S4 - 3 * q * t2 - 3 - 2 * q
                t6 = -S6 - 5 * q * t4 - 5 - 9 * q * q * t2 - 9 * q - 5 * q * q
                t8 = -S8 - 7 * q * t6 - 7 - 20 * q * q * t4 - 20 * q - 28 * q ** 3 * t2 - 28 * q * q - 14 * q ** 3
                if E == 0:                                       # T_0 = (q - 1) / q at E = 0 in place of -1 / q
                    t2 = -S2 - 1 + q
                    t4 = -S4 - 3 * q * (t2) - 3 - 2 * q + 2 * q * q
                    t6 = t8 = None
                sums[E][6].append(t6)
                sums[E][8].append(t8)
        for E in range(1, p):
            for n in (6, 8):
                predicted_bad = any((E - 4 * j) % p == 0 for j in range(-(n // 2), n // 2 + 1))
                c = count.numbers_at_prime(sums[E][n], degree=n, weight=n - 1, p=p)
                good = any(x["whole"] and x["sizes"] and x["checks"] for x in c)
                agree[n][1] += 1
                agree[n][0] += (good != predicted_bad)
                out[f"{n},{p},{E}"] = {"predicted_bad": predicted_bad, "good": good}
        print(p, {n: tuple(v) for n, v in agree.items()}, round(time.time() - t0), "s", flush=True)
    print("predicted bad = found bad:", {n: f"{v[0]} of {v[1]}" for n, v in agree.items()})
    json.dump({"agree": agree, "cases": out}, open(__file__.replace(".py", ".json"), "w"))
