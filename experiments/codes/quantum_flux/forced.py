"""Cycles every lift is forced to have, whatever the labels.

A closed walk in the base graph lifts to a cycle when its holonomy (the product of labels around
it) is the identity. Some walks have trivial holonomy for every labelling from a given kind of
group: zero net winding, for abelian groups. Drawing labels at random over a huge modulus finds
exactly those, since anything else is trivial only by a one-in-a-million accident.

Run:  python3 experiments/codes/quantum_flux/forced.py      (about four minutes)
"""
import random

J, K = 3, 6
P = 1_000_003


def main():
    rng = random.Random(5)
    rand = lambda: rng.randrange(P)
    # gauge fixing: labels on row 0 and column 0 are the identity
    heis = {(i, j): (rand(), rand(), rand()) if i and j else (0, 0, 0) for i in range(J) for j in range(K)}
    ab = {(i, j): rand() if i and j else 0 for i in range(J) for j in range(K)}
    mul = lambda x, y: ((x[0] + y[0]) % P, (x[1] + y[1]) % P, (x[2] + y[2] + x[0] * y[1]) % P)
    inv = lambda x: ((-x[0]) % P, (-x[1]) % P, (-x[2] + x[0] * x[1]) % P)

    def out(e):
        """Directed edges leaving the head of e, excluding its reverse. Check-to-bit edges are
        i*K + j; bit-to-check edges are J*K + i*K + j."""
        if e < J * K:
            i, j = divmod(e, K)
            return [J * K + i2 * K + j for i2 in range(J) if i2 != i]
        i, j = divmod(e - J * K, K)
        return [i * K + j2 for j2 in range(K) if j2 != j]

    def label(e):
        if e < J * K:
            return heis[divmod(e, K)], ab[divmod(e, K)]
        k = divmod(e - J * K, K)
        return inv(heis[k]), -ab[k]

    print(f"base: {J} checks x {K} bits, all joined. Classes are closed walks up to rotation and reversal.")
    print(f"{'length':>6}{'classes':>10}{'forced, abelian':>17}{'forced, Heisenberg':>20}")
    for L in (4, 6, 8, 10, 12, 14):
        total = n_ab = n_heis = 0
        for e0 in range(2 * J * K):
            h0, a0 = label(e0)
            stack = [(e0, 1, h0, a0)]
            while stack:
                e, d, h, a = stack.pop()
                for f in out(e):
                    hf, af = label(f)
                    h2, a2 = mul(h, hf), (a + af) % P
                    if d + 1 < L:
                        stack.append((f, d + 1, h2, a2))
                    elif e0 in out(f):
                        total += 1
                        n_ab += a2 == 0
                        n_heis += h2 == (0, 0, 0)
        c = 2 * L
        print(f"{L:>6}{total // c:>10}{n_ab // c:>17}{n_heis // c:>20}", flush=True)


if __name__ == "__main__":
    main()
