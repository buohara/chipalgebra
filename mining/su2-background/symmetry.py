"""The count split by the symmetry group of the equation (Galois, Langlands).

Symmetries of (M - u1 - u2 - u3 - u4)^2 + u1^2 + u2^2 + u3^2 = c:
    X_i -> 1/X_i for each of the four directions       (four mirrors; su2count.py splits by these: the sums T[j][e])
    the permutations of the directions 1, 2, 3          (S_3)
Together they form a group of 96 elements: the 48 mirror-rotations of the cube in directions 1, 2, 3 (the group
of the lattice that the quarter-turn background leaves in place; its rotations are the 24 turns of the
48-rotor group of equation.py taken up to sign) times the mirror of direction 4. The count is then a sum over
the representations of this group, each with the multiplicity of its dimension.

S_3 acts inside the sums T[2][1] and T[3][1]:
    T[2][1] = T+ + T-                      (even and odd under the swap of the two marked directions)
    T[3][1] = T_triv + T_sgn + 2 T_std     (the three representations of S_3; the two-dimensional one twice)

How a part is counted. For a permutation g, T^g counts the points that the Frobenius map sends to their image
under g: for the swap, u1 and u2 are a conjugate pair in the field of p^2 elements; for the 3-cycle, u1, u2, u3
are the conjugates of one element of the field of p^3 elements. Then
    T_triv = (T^e + 3 T^swap + 2 T^cycle) / 6,  T_sgn = (T^e - 3 T^swap + 2 T^cycle) / 6,  T_std = (T^e - T^cycle) / 3,
    T+- = (T^e +- T^swap) / 2.
T^e is checked against su2count.pieces. The parts must be whole numbers, which is a check of the twisted counts.

Result for the symmetric part (derived by summing over the third symmetric function, which enters one square
test only; checked here at every M and prime of the run):
    T_triv(M) = q * sum over x of chi(-(x^2 - 2(c-8)) ((x-M)^2 - 4)) = -q chi(-1) - q a(E0_M),
    E0_M: y^2 = -(x^2 - 2(c-8)) ((x-M)^2 - 4)      (M = 8: 5152.e for c = 12, 5472.g for c = 20).
The even part T+ is treated in plus.py. The parts T-, T_sgn and T_std are not divisible by p: they are the new
numbers of size p^(3/2).

Ranks (the number of numbers at a prime, all sizes together) by the fixed-point rule: the trace of a
permutation on the numbers is the Euler number of the set it fixes. For c = 12 and general M the Euler numbers
are -72 (all of T[3][1]), 22 (u1 = u2) and -6 (u1 = u2 = u3), and -28 and 10 for T[2][1]. This gives
    T_triv 3, T_sgn 25, T_std 22;   T+ 9, T- 19        (c = 20: 3, 29, 24; 9, 19).
The 3 and the 9 agree with the fits (2 + 1 and 6 + 2 + 1). The Euler numbers were computed by hand.

Output: for each part the moments of part / p^(3/2) over all M, for the primes 29..101 and for eight primes
149..499, and the mean products between the parts. Independent parts each have second moment 1.
For the 3-cycle the field of p^3 elements is not built: the conjugate triples are the irreducible cubics.

Run:  python3 mining/su2-background/symmetry.py           (about 2 minutes)
      python3 mining/su2-background/symmetry.py --lmfdb   (adds two LMFDB lookups)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su2count as S  # noqa: E402
from route import count  # noqa: E402


def chi_table(p):
    t = np.full(p, -1, dtype=np.int64)
    t[(np.arange(p) ** 2) % p] = 1
    t[0] = 0
    return t


def distributions(p, marked):
    """D^g[s, r] for g = identity, swap of directions 1 and 2, and (marked = 3 only) the 3-cycle.
    marked = 3: the weight is chi(u_a^2 - 4) on all three directions; marked = 2: on directions 1 and 2 only.
    One loop over the first variable, so memory stays at p^2."""
    ch = chi_table(p)
    u = np.arange(p)
    w = ch[(u * u - 4) % p]
    w3 = w if marked == 3 else np.ones(p, dtype=np.int64)
    B, V = (a.ravel() for a in np.meshgrid(u, u, indexing="ij"))
    out = {g: np.zeros(p * p) for g in (("e", "swap", "cycle") if marked == 3 else ("e", "swap"))}
    for a in range(p):
        # identity: u1 = a, u2 = B, u3 = V
        out["e"] += np.bincount(((a + B + V) % p) * p + (a * a + B * B + V * V) % p,
                                weights=w[a] * w[B] * w3[V], minlength=p * p)
        # swap: u1, u2 conjugate over the field of p^2 elements; a = u1 + u2, B = u1 u2, V = u3.
        # 1 - chi(a^2 - 4B) ordered pairs (u1, u2 = u1^p) have this sum and product: 2, 1 or 0
        wt = ch[((B + 4) ** 2 - 4 * a * a) % p] * w3[V] * (1 - ch[(a * a - 4 * B) % p])
        out["swap"] += np.bincount(((a + V) % p) * p + (a * a - 2 * B + V * V) % p, weights=wt, minlength=p * p)
        if marked == 3:
            # 3-cycle: u1, u2, u3 the roots of x^3 - a x^2 + e2 x - e3, conjugate over the field of p^3 elements:
            # 3 elements for an irreducible cubic, 1 for a triple root in the field, 0 otherwise.
            # The weight is chi of the product of the u_i^2 - 4, which is f(2) f(-2).
            e2 = u[:, None]
            roots = np.zeros((p, p), dtype=np.int64)                       # roots[e2, e3] = number of roots in the field
            g = (u[None, :] ** 3 - a * u[None, :] ** 2 + e2 * u[None, :]) % p     # e3 = g(root)
            np.add.at(roots, (np.repeat(u, p), g.ravel()), 1)
            n = np.where(roots == 0, 3, 0)
            if p % 3:                                                       # triple root t: a = 3t, e2 = 3t^2, e3 = t^3
                t = a * pow(3, -1, p) % p
                n[3 * t * t % p, t ** 3 % p] = 1
            E2, E3 = np.meshgrid(u, u, indexing="ij")
            f2 = (8 - 4 * a + 2 * E2 - E3) % p
            fm2 = (-8 - 4 * a - 2 * E2 - E3) % p
            wt = ch[(f2 * fm2) % p] * n
            out["cycle"] += np.bincount((np.full(p * p, a) * p + ((a * a - 2 * E2) % p).ravel()), weights=wt.ravel(),
                                        minlength=p * p)
    return {k: np.rint(v).astype(np.int64).reshape(p, p) for k, v in out.items()}


def sums(p, c, D):
    """T^g(M) for every M: sum over s, r of D[s, r] R[M - s, c - r], R[x, t] = sum over rho^2 = t of chi((x - rho)^2 - 4)"""
    ch = chi_table(p)
    R = np.zeros((p, p), dtype=np.int64)
    x = np.arange(p)
    for rho in range(p):
        R[:, rho * rho % p] += ch[((x - rho) ** 2 - 4) % p]
    Rc = R[:, (c - np.arange(p)) % p]                      # Rc[x, r] = R[x, c - r]
    out = np.zeros(p, dtype=np.int64)
    for s in range(p):
        out += Rc[(x - s) % p, :] @ D[s, :]
    return out


def parts(p, c):
    D3, D2 = distributions(p, 3), distributions(p, 2)
    T3 = {g: sums(p, c, D3[g]) for g in D3}
    T2 = {g: sums(p, c, D2[g]) for g in D2}
    six = [T3["e"] + 3 * T3["swap"] + 2 * T3["cycle"], T3["e"] - 3 * T3["swap"] + 2 * T3["cycle"], T3["e"] - T3["cycle"]]
    two = [T2["e"] + T2["swap"], T2["e"] - T2["swap"]]
    whole = all((v % 6 == 0).all() for v in six[:2]) and (six[2] % 3 == 0).all() and all((v % 2 == 0).all() for v in two)
    return {"triv": six[0] // 6, "sgn": six[1] // 6, "std": six[2] // 3, "plus": two[0] // 2, "minus": two[1] // 2,
            "T31": T3["e"], "T21": T2["e"]}, whole


if __name__ == "__main__":
    groups = (("29..101", S.primes(29, 102)), ("149..499", [149, 199, 251, 307, 349, 401, 449, 499]))
    for c in (12, 20):
        for label, P in groups:
            data = {k: [] for k in ("triv", "sgn", "std", "plus", "minus")}
            agree = whole_all = True
            triv_ok = triv_n = 0
            for p in P:
                parts_p, whole = parts(p, c)
                T, _ = S.pieces(count.Field(p), cs=(c,))
                agree &= bool((parts_p["T31"] == T[c][3][1]).all() and (parts_p["T21"] == T[c][2][1]).all())
                ch, xs = chi_table(p), np.arange(p)
                quartic = -(xs[None, :] ** 2 - 2 * (c - 8)) * ((xs[None, :] - xs[:, None]) ** 2 - 4)
                triv_ok += int((parts_p["triv"] == p * ch[quartic % p].sum(axis=1)).sum())
                triv_n += p
                whole_all &= bool(whole)
                for k in data:
                    data[k].append(parts_p[k] / p ** 1.5)
            x = {k: np.concatenate(v) for k, v in data.items()}
            print(f"block c = {c}, primes {label} ({len(P)} primes), all M: {len(x['triv'])} values of each part")
            print(f"   T^e equals the sums of su2count.pieces: {agree};  every part is a whole number: {whole_all}")
            print(f"   T_triv = q * (sum of the square test of the quartic of E0_M): {triv_ok} of {triv_n} pairs (p, M)")
            for k in ("plus", "minus", "triv", "sgn", "std"):
                print(f"   {k:6s} mean {x[k].mean():+.3f}  second moment {np.mean(x[k] ** 2):.3f}"
                      f"  fourth {np.mean(x[k] ** 4):.3f}  sixth {np.mean(x[k] ** 6):.2f}  largest {np.abs(x[k]).max():.2f}")
            cor = lambda a, b: float(np.mean(x[a] * x[b]))
            print(f"   products: plus.minus {cor('plus', 'minus'):+.3f};  triv.sgn {cor('triv', 'sgn'):+.3f},"
                  f" triv.std {cor('triv', 'std'):+.3f}, sgn.std {cor('sgn', 'std'):+.3f}")
            print(f"   second moment of T[2][1] = {np.mean((x['plus'] + x['minus']) ** 2):.3f} (two parts),"
                  f" of T[3][1] = {np.mean((x['triv'] + x['sgn'] + 2 * x['std']) ** 2):.3f} (1 + 1 + 4 = 6)", flush=True)
    import cypari
    pari = cypari.pari
    from route import identify
    print("the curve E0_M of the symmetric part; bad primes against the special values (M -+ 2)^2 = 2(c - 8)")
    ok = n = 0
    for c in (12, 20):
        for M in range(0, 13):
            norm = ((M - 2) ** 2 - 2 * (c - 8)) * ((M + 2) ** 2 - 2 * (c - 8))
            if norm == 0:
                continue
            E = pari(f"ellminimalmodel(ellinit(ellfromeqn(y^2+(x^2-{2 * (c - 8)})*((x-{M})^2-4))))")
            N = int(pari.ellglobalred(E)[0])
            bad = [int(q) for q in pari.factor(N)[0] if int(q) > 3]
            pred = [int(q) for q in pari.factor(abs(norm))[0] if int(q) > 3]
            ok += int(set(bad) <= set(pred))
            n += 1
            line = f"   c = {c}, M = {M:2d}: conductor {N:6d}, bad primes above 3: {bad}, primes of the norm: {pred}"
            if M == 8 and "--lmfdb" in sys.argv:
                r = identify.curve([int(E[i]) for i in range(5)], N)
                line += f"  LMFDB {r.get('label')}"
            print(line)
    print(f"   bad primes above 3 all among the primes of the norm: {ok} of {n} curves")
