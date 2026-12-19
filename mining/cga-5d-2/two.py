"""The prime 2. Counts of u1 + ... + u5 = M over the fields of 2^k elements, k = 1 .. 12, by the Walsh transform,
checked against plain enumeration for k = 2, 3. Fits the numbers at 2 for odd M (M = 1 modulo 2) and even M.
Run time: 20 seconds."""
import itertools
import json

import numpy as np

import lib5
import ewcount as ew
from route import count

K = 12
sums = {0: [], 1: []}
for k in range(1, K + 1):
    B = lib5.B_two(k)
    q = 1 << k
    for m in (0, 1):
        sums[m].append(int(B[5][m]))
    if k in (2, 3):
        c = ew.field2(k)
        us = np.repeat(np.arange(q), c)
        tot = np.zeros(q, dtype=np.int64)
        for a in itertools.product(us, repeat=2):
            rest = us[:, None, None] ^ us[None, :, None] ^ us[None, None, :] ^ a[0] ^ a[1]
            tot += np.bincount(rest.ravel(), minlength=q)
        for m in (0, 1):
            N = ((q - 1) ** 5 + 1) // q + 5 * q + 4 + int(B[5][m]) + 4 * q * int(B[3][m]) + 5 * q * q * int(B[1][m])
            print(f"field of {q} elements, M = {m}: enumeration {int(tot[m])}, formula {N}")
print("power sums of the new piece at 2, odd M:", sums[1])
print("power sums of the new piece at 2, even M:", sums[0])
out = {"sums_odd": sums[1], "sums_even": sums[0]}
for cand in count.numbers_at_prime(sums[1], 5, 4, 2):
    print("odd M, five numbers of size 4:", cand)
    if cand["checks"]:
        out["odd"] = [1, -cand["e"][0], cand["e"][1], -cand["e"][2], cand["e"][3], -cand["e"][4]]
print("even M, factor with no assumption from 6 sums:", lib5.factor_from_sums(sums[0][:6]))
print("even M: B5 / 2^k:", [s / 2 ** (k + 1) for k, s in enumerate(sums[0])])
json.dump(out, open("two.json", "w"), indent=1)
