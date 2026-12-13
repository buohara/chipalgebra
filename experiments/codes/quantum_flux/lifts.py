"""Codes from a small graph lifted by a group: girth, number of shortest cycles, spectral gap.

Base graph: J checks and K bits, every check joined to every bit. A lift puts a group element
s_ij on each edge. The lifted code has checks (i, g) and bits (j, g), with (i, g) joined to
(j, s_ij g). Labels on a spanning tree can be set to the identity without changing the code
(gauge fixing), so only (J-1)(K-1) labels are free.

Run:  python3 experiments/codes/quantum_flux/lifts.py
"""
import argparse
import itertools
import time

import numpy as np


class Group:
    def __init__(self, name, elements, mul):
        el = list(elements)
        idx = {e: i for i, e in enumerate(el)}
        self.name, self.n = name, len(el)
        self.table = np.array([[idx[mul(a, b)] for b in el] for a in el], dtype=np.int64)
        self.e = next(i for i in range(self.n) if (self.table[i] == np.arange(self.n)).all())
        self.abelian = bool((self.table == self.table.T).all())


def cyclic(n):
    return Group(f"Z/{n}", range(n), lambda a, b: (a + b) % n)


def affine(p):
    """x -> a x + b over Z/p. Commutators are translations, so commutators commute."""
    return Group(f"AGL(1,{p})", [(a, b) for a in range(1, p) for b in range(p)],
                 lambda x, y: (x[0] * y[0] % p, (x[0] * y[1] + x[1]) % p))


def heisenberg(m):
    """(a, b, c)(a', b', c') = (a + a', b + b', c + c' + a b') over Z/m: the shifts of a charged
    particle on a mesh in a magnetic field. Commutators are central, so a closed walk's label
    depends only on its net winding and the flux it encloses."""
    return Group(f"Heis({m})", list(itertools.product(range(m), repeat=3)),
                 lambda x, y: ((x[0] + y[0]) % m, (x[1] + y[1]) % m, (x[2] + y[2] + x[0] * y[1]) % m))


def _sl2(p):
    return [m for m in itertools.product(range(p), repeat=4) if (m[0] * m[3] - m[1] * m[2]) % p == 1]


def _mm(x, y, p):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % p, (a * f + b * h) % p, (c * e + d * g) % p, (c * f + d * h) % p)


def sl2(p):
    return Group(f"SL(2,{p})", _sl2(p), lambda x, y: _mm(x, y, p))


def psl2(p):
    canon = lambda m: min(m, tuple((-v) % p for v in m))
    return Group(f"PSL(2,{p})", sorted({canon(m) for m in _sl2(p)}), lambda x, y: canon(_mm(x, y, p)))


def lift(G, lab, J, K):
    """Neighbour table of the lifted graph; checks are i*n+g, bits J*n + j*n + g; -1 pads."""
    n = G.n
    nbr = -np.ones(((J + K) * n, max(J, K)), dtype=np.int64)
    g = np.arange(n)
    for i in range(J):
        for j in range(K):
            h = G.table[lab[i][j], g]
            nbr[i * n + g, j] = J * n + j * n + h
            nbr[J * n + j * n + h, i] = i * n + g
    return nbr


def first_meeting(nbr, src):
    """Breadth-first from src. Returns (k, c): the first depth at which two paths meet, and the
    number of cycles of length 2k through src (meaningful when 2k is the girth)."""
    front, par = np.array([src]), np.array([-2])
    for d in range(1, 64):
        nb = nbr[front]
        ok = (nb >= 0) & (nb != par[:, None])
        nxt, p = nb[ok], np.repeat(front, ok.sum(1))
        _, m = np.unique(nxt, return_counts=True)
        if m.max() > 1:
            return d, int((m * (m - 1) // 2).sum())
        front, par = nxt, p
    raise RuntimeError("no cycle")


def evaluate(G, lab, J, K, floor=0):
    """(girth, number of girth cycles), or None as soon as the girth is known to be below 2*floor."""
    nbr = lift(G, lab, J, K)
    reps = [i * G.n + G.e for i in range(J)] + [(J + j) * G.n + G.e for j in range(K)]
    found = []
    for s in reps:
        k, c = first_meeting(nbr, s)
        if k < floor:
            return None
        found.append((k, c))
    k = min(k for k, _ in found)
    return 2 * k, G.n * sum(c for kk, c in found if kk == k) // (2 * k)


def second_eigenvalue(G, lab, J, K):
    n = G.n
    B = np.zeros((J * n, K * n))
    g = np.arange(n)
    for i in range(J):
        for j in range(K):
            B[i * n + g, j * n + G.table[lab[i][j], g]] = 1
    ev = np.sqrt(np.clip(np.linalg.eigvalsh(B @ B.T), 0, None))
    return ev[-2]


def search(G, J, K, iters, restarts, rng):
    """Hill-climb on the free labels: maximize girth, then minimize the number of girth cycles."""
    free = [(i, j) for i in range(1, J) for j in range(1, K)]
    best = None
    for _ in range(restarts):
        lab = [[G.e] * K for _ in range(J)]
        for i, j in free:
            lab[i][j] = int(rng.integers(G.n))
        score = evaluate(G, lab, J, K)
        for _ in range(iters):
            i, j = free[rng.integers(len(free))]
            old, lab[i][j] = lab[i][j], int(rng.integers(G.n))
            s = evaluate(G, lab, J, K, floor=score[0] // 2)
            if s is not None and (s[0] > score[0] or s[1] <= score[1]):
                score = s
            else:
                lab[i][j] = old
        if best is None or (score[0], -score[1]) > (best[0][0], -best[0][1]):
            best = (score, [row[:] for row in lab])
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--J", type=int, default=3)
    ap.add_argument("--K", type=int, default=6)
    ap.add_argument("--iters", type=int, default=3000)
    ap.add_argument("--restarts", type=int, default=4)
    args = ap.parse_args()
    J, K = args.J, args.K
    rng = np.random.default_rng(1)
    ram = np.sqrt(J - 1) + np.sqrt(K - 1)
    print(f"base: {J} checks x {K} bits, all joined; trivial eigenvalue {np.sqrt(J * K):.3f}, "
          f"Ramanujan bound {ram:.3f}")
    print(f"{'group':<12}{'order':>6}{'abelian':>9}{'bits':>7}{'girth':>7}{'girth cycles':>14}"
          f"{'2nd eig':>9}{'secs':>6}")
    pairs = [(cyclic(729), heisenberg(9)), (cyclic(1331), heisenberg(11)),
             (cyclic(660), psl2(11))]
    for A, N in pairs:
        if A.n != N.n:
            raise ValueError("pair sizes differ")
        for G in (A, N):
            t = time.time()
            (girth, count), lab = search(G, J, K, args.iters, args.restarts, rng)
            lam = second_eigenvalue(G, lab, J, K)
            print(f"{G.name:<12}{G.n:>6}{str(G.abelian):>9}{K * G.n:>7}{girth:>7}{count:>14}"
                  f"{lam:>9.3f}{time.time() - t:>6.0f}")


if __name__ == "__main__":
    main()
