"""A prediction checked: L(2) = k W_24 / pi^2 with k a whole number, at a mass not used to find the rule.

The rule was read from M = 6, 13/2, 7, 8, 9, 10 (values.py). M = 19/3 has conductor 428571 and its L(2) was
already computed at 19 digits by even.py (centre/19_3.json, kept in double precision: 15 digits). Written before
the run: pi^2 L(2) / W_24 is a whole number. Run time: 20 seconds. Writes values_predict.json.
"""
import json
from fractions import Fraction

import mpmath as mp

import values

mp.mp.dps = 30
M = Fraction(19, 3)
r = json.load(open("centre/19_3.json"))
P2, P4 = values.period(M, 2, 0), values.period(M, 4, 0)
d2, d4 = -values.period(M, 2, 1), -values.period(M, 4, 1)
W = P2 * d4 - d2 * P4
k = mp.pi ** 2 * mp.mpf(r["L2"]) / W
print("M = 19/3: W_24 =", mp.nstr(W, 20), " L(2) =", r["L2"], " pi^2 L(2) / W_24 =", mp.nstr(k, 16))
json.dump({"M": "19/3", "W_24": str(W), "L2": r["L2"], "k": str(k), "nearest_whole": int(mp.nint(k)),
           "distance": float(abs(k - mp.nint(k)))}, open("values_predict.json", "w"), indent=1)
