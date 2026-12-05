"""H2: which change to the mesh theory produces the per-prime numbers with the sign (-1/p) attached?
Reference curve E: 5 = X + 1/X + Y + 1/Y  (square mesh, M = 5; also the electron with m = 1/2, X = z^2)."""
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [p for p in range(7, 80) if all(p % d for d in range(2, int(p**0.5) + 1))]
def run(p):
    inv = [0] + [pow(x, -1, p) for x in range(1, p)]
    a = p - 3 - sum(1 + leg((5 - x - inv[x]) ** 2 - 4, p) for x in range(1, p))
    # A. one direction counted negatively (Lorentzian metric / sign flip of one hop): 5 = Y + 1/Y - X - 1/X
    A = p - 3 - sum(1 + leg((5 + x + inv[x]) ** 2 - 4, p) for x in range(1, p))
    # B. genuine oscillations: X = c + i s with c^2 + s^2 = 1; equation 5 = 2 c1 + 2 c2
    nc = [1 + leg(1 - c * c, p) for c in range(p)]
    half5 = 5 * pow(2, -1, p)
    B = sum(nc[c] * nc[(half5 - c) % p] for c in range(p))
    Bn = p - B                                        # compare up to the constant from points at infinity
    # C. single-step (Dirac) variables: X = z^2, Y = w^2. Extra sums over E weighted by 'is X a square', 'is XY a square'
    SX = SXY = 0
    for x in range(1, p):
        c = (5 - x - inv[x]) % p                      # y + 1/y = c
        for y in range(1, p):
            if (y + inv[y]) % p == c:
                SX += leg(x, p); SXY += leg(x * y, p)
    return a, A, Bn, -SX, -SXY
print("  p  mod4    a_p  (-1/p)a_p |  A: one hop sign flipped   B: oscillations   C: weight 'X square'   C: weight 'XY square'")
for p in primes:
    a, A, Bn, CX, CXY = run(p)
    print("%3d   %d   %4d   %4d     |  %4d                      %4d              %4d                  %4d" % (p, p % 4, a, leg(-1, p) * a, A, Bn, CX, CXY))
