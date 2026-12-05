"""Step 2: codes with repair groups, on the mesh constraint and on the line. Symbols are bytes.

Mesh code. Positions are the solutions of X + 1/X + Y + 1/Y = 1 that come in full groups of four
    (X, Y), (1/X, Y), (X, 1/Y), (1/X, 1/Y).
Stored values are f = a(u) + b(u) X + c(u) Y with u = X + 1/X (the same for all four partners),
a of degree <= A, b and c of degree <= A - 1. So there are k = 3A + 1 data symbols, and within a
group  f(X,Y) + f(1/X,1/Y) = f(1/X,Y) + f(X,1/Y):  a lost byte is the xor of its three partners.

Line code, for comparison (the usual grouped code). Positions are all 256 bytes x, grouped by the
value of g = x^4 + x (64 groups of four). Stored values are f = a(g) + b(g) x + c(g) x^2 with the
same degree limits, again k = 3A + 1.

A nonzero f of this kind has at most 4A zeros, so any 4A + 1 surviving positions fix the message.
No code with repair groups of four can do better than that (the known bound is n - k - ceil(k/3) + 2
differing places, which equals n - 4A here).

Checked below, for each code:
  1. the number of data symbols is 3A + 1;
  2. every position of random blocks equals the xor of its three partners;
  3. random sets of 4A + 1 surviving positions always fix the message;
  4. there is a set of 4A surviving positions that does not (so 4A + 1 is exact).

Run:  python3 grouped_code.py
"""
import numpy as np

from mesh_code import Bytes, power, reduce_rows

rng = np.random.default_rng(2)
F = Bytes()


def rank(A):
    return len(reduce_rows(F, A)[1])


def mesh_positions(M=1):
    inv = lambda a: int(F.inv(a))
    groups = {}
    for X in range(1, 256):
        for Y in range(1, 256):
            if X ^ inv(X) ^ Y ^ inv(Y) == M:
                groups.setdefault(X ^ inv(X), []).append((X, Y))
    groups = {u: g for u, g in groups.items() if len(g) == 4}
    pts = [(u, X, Y) for u, g in sorted(groups.items()) for X, Y in g]
    label = np.array([p[0] for p in pts], dtype=np.int64)       # u, constant on a group
    return label, np.array([p[1] for p in pts], dtype=np.int64), np.array([p[2] for p in pts], dtype=np.int64)


def line_positions():
    x = np.arange(256, dtype=np.int64)
    g = F.add(power(F, x, 4), x)                                 # x^4 + x, constant on a group
    order = np.argsort(g, kind="stable")
    return g[order], x[order], F.mul(x[order], x[order])


def generator(label, e1, e2, A):
    """Columns: label^j (j <= A), label^j e1 and label^j e2 (j <= A - 1)."""
    pw = [power(F, label, j) for j in range(A + 1)]
    return np.stack(pw + [F.mul(pw[j], e1) for j in range(A)] + [F.mul(pw[j], e2) for j in range(A)], axis=1)


def report(name, label, e1, e2, A, trials=100):
    n, G = len(label), generator(label, e1, e2, A)
    k = rank(G)
    # 2. local repair on random blocks
    bad = 0
    for _ in range(20):
        m = rng.integers(0, 256, G.shape[1])
        c = np.zeros(n, dtype=np.int64)
        for j in range(G.shape[1]):
            c = F.add(c, F.mul(m[j], G[:, j]))
        quad = c.reshape(-1, 4)
        bad += int((quad[:, 0] ^ quad[:, 1] ^ quad[:, 2] ^ quad[:, 3]).any())
    # 3. random sets of 4A + 1 survivors
    full = sum(rank(G[rng.choice(n, 4 * A + 1, replace=False)]) == k for _ in range(trials))
    # 4. A whole groups survive: 4A positions that do not fix the message
    short = rank(G[: 4 * A])
    print(f"{name:5s}  positions {n:3d} in {n // 4} groups   data symbols {k:3d} (3A+1 = {3 * A + 1})   data fraction {k / n:.3f}")
    print(f"       xor-of-partners rule broken in {bad} of 20 random blocks")
    print(f"       {4 * A + 1} random survivors fix the message: {full}/{trials};   one set of {4 * A} survivors has rank {short} < {k}")
    print(f"       so any {n - 4 * A - 1} losses are survived, and a single loss is repaired by reading 3 bytes\n")
    return n, k


if __name__ == "__main__":
    label, X, Y = mesh_positions()
    assert all(len(set(label[i:i + 4])) == 1 for i in range(0, len(label), 4))
    n1, k1 = report("mesh", label, X, Y, A=60)
    g, x, x2 = line_positions()
    assert all(len(set(g[i:i + 4])) == 1 for i in range(0, 256, 4))
    n2, k2 = report("line", g, x, x2, A=55)
    ks = round(0.647 * 255)
    print(f"standard code without groups, same data fraction: positions 255, data symbols {ks}:")
    print(f"       any {255 - ks} losses are survived, and a single loss is repaired by reading {ks} bytes")
