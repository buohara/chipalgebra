"""The shells of the nucleus, attached by states.  Run time: under 1 second.

Data: the oscillator levels of a quantum mechanics course. Shell N = 0, 1, 2, .. holds the orbital momenta
l = N, N - 2, .., and each l with spin 1/2 gives the levels j = l + 1/2 and j = l - 1/2 with 2j + 1 states each.
Hand case: N = 2 holds l = 2 (j = 5/2, 3/2: 6 + 4 states) and l = 0 (j = 1/2: 2 states), 12 states in all.
With a strong coupling of spin and orbit the level of largest j of each shell, j = N + 1/2 with 2N + 2 states,
drops into the shell below (Mayer and Jensen). The script builds both groupings, prints the shell sizes and the
filled totals, and compares them with the measured closed-shell numbers 2, 8, 20, 28, 50, 82, 126.
"""
import json
from fractions import Fraction

MAGIC = [2, 8, 20, 28, 50, 82, 126]


def oscillator(nmax):
    shells = []
    for N in range(nmax):
        levels = []
        for l in range(N, -1, -2):
            for j2 in (2 * l + 1, 2 * l - 1):
                if j2 > 0:
                    levels.append((N, l, j2))
        shells.append(levels)
    return shells


def size(levels):
    return sum(j2 + 1 for _, _, j2 in levels)


if __name__ == "__main__":
    sh = oscillator(9)
    osc = [size(s) for s in sh[:8]]
    # one level of each j per shell
    print("levels by 2j in shell N = 4:", sorted(j2 for _, _, j2 in sh[4]))
    so = []
    for N in range(8):                                           # spin-orbit grouping: lose own top level, gain the next one's
        own = [lv for lv in sh[N] if lv[2] != 2 * N + 1] if N > 0 else list(sh[0])
        gain = [lv for lv in sh[N + 1] if lv[2] == 2 * N + 3] if N > 0 else []
        so.append(own + gain)
    # N = 0 keeps its only level; the top level of N = 1 (p3/2) is then a shell of its own in this grouping
    so_sizes = [2] + [4] + [size(s) for s in so[1:]]
    so_sizes = so_sizes[:8]
    cum = lambda xs: [sum(xs[:i + 1]) for i in range(len(xs))]
    print("oscillator shell sizes ", osc, " k^2 + k:", [k * k + k for k in range(1, 9)])
    print("oscillator filled      ", cum(osc))
    print("spin-orbit shell sizes ", so_sizes, " k^2 - k + 2:", [k * k - k + 2 for k in range(1, 9)])
    print("spin-orbit filled      ", cum(so_sizes))
    a, b = set(cum(osc)), set(cum(so_sizes))
    print("measured", MAGIC)
    print("  in the oscillator series:", [m for m in MAGIC if m in a], f"({sum(m in a for m in MAGIC)} of 7)")
    print("  in the spin-orbit series:", [m for m in MAGIC if m in b], f"({sum(m in b for m in MAGIC)} of 7)")
    print("  in one of the two:", sum((m in a) or (m in b) for m in MAGIC), "of 7")
    # the series: sum a(k) / k^s as whole multiples of zeta(s - 2), zeta(s - 1), zeta(s)
    rows = {"hydrogen 2k^2": (2, 0, 0), "oscillator k^2 + k": (1, 1, 0), "spin-orbit k^2 - k + 2": (1, -1, 2)}
    zeta0 = {2: Fraction(0), 1: Fraction(-1, 12), 0: Fraction(-1, 2)}        # zeta(-2), zeta(-1), zeta(0)
    for name, (c2, c1, c0) in rows.items():
        v0 = c2 * zeta0[2] + c1 * zeta0[1] + c0 * zeta0[0]
        print(f"{name:26s} = {c2} zeta(s-2) + {c1} zeta(s-1) + {c0} zeta(s);  residues at s = 3, 2, 1: {c2}, {c1}, {c0};  value at s = 0: {v0}")
    json.dump({"oscillator": osc, "spin_orbit": so_sizes, "magic": MAGIC}, open(__file__.replace(".py", ".json"), "w"))
