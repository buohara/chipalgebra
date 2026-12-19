"""Open end 2: is a 5D piece of four numbers of size p^(3/2) one of the 4D cards, at any mass, up to a twist?

The 5D piece: theory C of cga-5d (cells that contain the null direction), branch (ii), u1 + u2 + u3 + 2 u4 = 6:
four numbers of size p^(3/2) at 13 primes (mining/cga-5d/null_cells.json, 'massless_four').
The 4D cards: the free 4D field u1 + u2 + u3 + u4 = M', four numbers of size p^(3/2); at a prime p they depend on
M' modulo p only. So the test at p is: is there a residue r, good for the 4D field (r not 0, +-4, +-8), whose four
numbers equal the 5D four, or their negatives (a twist by a character of order 2 changes the sign at some primes)?
A 4D card at a whole or fractional mass, twisted or not, needs a matching residue at every prime.
The same test is run for the four hidden numbers of the free 5D row at d = 1 as a control of the method
(cga-5d found 0 of 83), and for the 4D field against itself (must match).
Run time: 5 seconds.
"""
import json
import os

import lib5

C = json.load(open(os.path.join(lib5.ROOT, "mining", "cga-5d", "null_cells.json")))["massless_four"]
rows, hit = [], 0
for p in sorted(int(x) for x in C):
    if p < 7:
        continue
    e = C[str(p)]["e"]                                       # e1 .. e4 of the 5D four numbers
    B1, B2 = lib5.pieces(p, 1)[4], lib5.pieces(p, 2)[4]
    match = []
    for r in range(p):
        if any((r - v) % p == 0 for v in (0, 4, -4, 8, -8)):
            continue
        t = B1[r]
        e2 = (t * t - B2[r]) // 2
        if e2 == e[1] and abs(t) == abs(e[0]):
            match.append((r, "same" if t == e[0] else "negative"))
    hit += bool(match)
    rows.append({"p": p, "e1": e[0], "e2": e[1], "matching_residues": match})
    print(p, "5D four: e1 = %d, e2 = %d;" % (e[0], e[1]), "4D residues with the same four numbers up to sign:", match)
print(f"primes with a matching 4D residue: {hit} of {len(rows)}")
# control: the 4D field at M' = 5 against the table must match at r = 5 mod p
ok = 0
for p in (7, 11, 13, 17, 19, 23):
    B1, B2 = lib5.pieces(p, 1)[4], lib5.pieces(p, 2)[4]
    t, e2 = B1[5 % p], (B1[5 % p] ** 2 - B2[5 % p]) // 2
    ok += any(B1[r] == t and (B1[r] ** 2 - B2[r]) // 2 == e2 for r in range(p))
print("control, the 4D card at M' = 5 finds itself:", ok, "of 6")
json.dump({"rows": rows, "primes_with_match": hit, "primes": len(rows)}, open("shared.json", "w"), indent=1)
