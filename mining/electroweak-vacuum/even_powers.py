"""Even powers: is a prime still in the conductor when M meets a special value to an even power of that prime?

Usage: python3 even_powers.py        (needs row.json; writes even_powers.json)
Run time: under a second.

Asked on the message board (message 2): in 3D the conductor rule holds only when a band edge or saddle met to an
even power is left out. Here every M of the strip (38 in sample, 11 predicted, all with the functional equation
established) is scanned for primes p whose power in a distance M - M0 (M0 = 0, +-4, +-8) is even and at least 2.
p >= 5 meets one special value only. p = 3 meets two at once when 3 does not divide M (4 = -8 modulo 3), and then
one of the two powers is 1, so those cases are listed apart. p = 2 is left out (it meets all five).
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def val(n, p):
    v = 0
    while n and n % p == 0:
        n //= p
        v += 1
    return v


if __name__ == "__main__":
    strip = json.load(open(os.path.join(HERE, "row.json")))["strip"]
    cases, three = [], []
    for r in strip:
        M, N = r["M"], r["conductor"]
        for p in (3, 5, 7, 11, 13, 17, 19, 23):
            for M0 in (0, 4, -4, 8, -8):
                v = val(M - M0, p)
                if v >= 2 and v % 2 == 0:
                    row = {"M": M, "p": p, "special value": M0, "power": v, "power of p in the conductor": val(N, p),
                           "predicted": bool(r.get("predicted_before_check"))}
                    (three if p == 3 and M % 3 else cases).append(row)
    print("p >= 5, or p = 3 dividing M: one special value met to an even power")
    for c in cases:
        print("  ", c)
    bad = sum(c["power of p in the conductor"] > 0 for c in cases)
    print(f"cases: {len(cases)}; the prime is in the conductor at {bad} of {len(cases)}"
          f" (p >= 5: {sum(c['power of p in the conductor'] > 0 for c in cases if c['p'] >= 5)} of {sum(c['p'] >= 5 for c in cases)})")
    print(f"p = 3 not dividing M (a second special value is met to the first power): {len(three)} cases,"
          f" 3 in the conductor at {sum(c['power of p in the conductor'] > 0 for c in three)}")
    json.dump({"cases": cases, "bad": [bad, len(cases)], "three_with_second_value": three},
              open(os.path.join(HERE, "even_powers.json"), "w"), indent=1)
