"""Proven multiplication counts for Clifford algebra products.

Run:  PYTHONPATH=src python3 experiments/multiplication_counts.py
"""
import random
import time

from chipalgebra.bilinear import CliffordProduct, clifford_scheme, textbook

CASES = [
    ("complex numbers", CliffordProduct(0, 1)),
    ("quaternions", CliffordProduct(0, 2)),
    ("plane", CliffordProduct(2, 0)),
    ("space", CliffordProduct(3, 0)),
    ("rotations in space", CliffordProduct(3, 0, even=True)),
    ("spacetime", CliffordProduct(1, 3)),
    ("Lorentz rotors", CliffordProduct(1, 3, even=True)),
    ("projective, 3D", CliffordProduct(3, 0, 1)),
    ("rigid motions (dual quaternions)", CliffordProduct(3, 0, 1, even=True)),
    ("conformal, 3D", CliffordProduct(4, 1)),
    ("conformal, even part", CliffordProduct(4, 1, even=True)),
    ("conformal, 2D", CliffordProduct(3, 1)),
    ("six dimensions", CliffordProduct(6, 0)),
]


def main():
    rng = random.Random(1)
    print(f"{'algebra':<34}{'':<22}{'dim':>4}{'textbook':>10}{'found':>7}{'extra bits':>12}{'adds':>7}  proven  16-bit")
    for label, alg in CASES:
        t0 = time.time()
        base, s = textbook(alg.T), clifford_scheme(alg)
        d = len(alg.elems)
        ok = True
        for _ in range(20):
            a = [rng.randrange(1 << 16) for _ in range(d)]
            b = [rng.randrange(1 << 16) for _ in range(d)]
            ok &= s.apply(a, b, 16) == base.apply(a, b, 16)
        print(f"{label:<34}{alg.name:<22}{d:>4}{base.rank:>10}{s.rank:>7}{s.extra_bits:>12}{s.staged_additions():>7}"
              f"  {'yes' if s.proves(alg.T) else 'NO':<6}  {'agrees' if ok else 'DISAGREES'}   ({time.time() - t0:.1f} s)")


if __name__ == "__main__":
    main()
