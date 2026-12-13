"""Every number in docs/sampling/sampling.tex, recomputed.

1. NTT modulo 17: length 8, step factor 2; an exact convolution.
2. Coprime sampling on a line: 6 sensors with spacing 4 and 4 with spacing 3; the differences they cover.
3. Whole-number rotors of size 5: the six rotors, the rotation of R = 1 + 2 e12.
4. Sampling directions with the six rotors: averaging operator on harmonics of degree l, against 2 sqrt5 / 6,
   and against six random rotations.
5. Quadrature with the point sets from rotor words, against random points of the same number.
6. Cl(3,0) modulo 13 splits into two 2 x 2 matrix blocks: the map, checked on random products; multiplication counts.
7. A rotor transform of length p + 1 = 6 modulo 5: a rotor R with R^6 = 1, inverse transform, convolution.
8. Coprime sampling in the plane with the rotor 2 + e12 and its reverse, against full square arrays.
"""
import itertools
import numpy as np
from scipy.special import sph_harm_y
from scipy.spatial.transform import Rotation

rng = np.random.default_rng(1)

# ---------------------------------------------------------------- 1. NTT modulo 17
def ntt(x, w, p):
    N = len(x)
    return [sum(x[j] * pow(w, j * k, p) for j in range(N)) % p for k in range(N)]

def intt(X, w, p):
    N = len(X)
    Ninv, winv = pow(N, -1, p), pow(w, -1, p)
    return [Ninv * sum(X[k] * pow(winv, j * k, p) for k in range(N)) % p for j in range(N)]

def section1():
    p, N, w = 17, 8, 2
    assert pow(w, N, p) == 1 and all(pow(w, k, p) != 1 for k in range(1, N))
    a = [1, 2, 3, 0, 0, 0, 0, 0]
    b = [2, 1, 0, 0, 0, 0, 0, 0]
    direct = [sum(a[j] * b[(n - j) % N] for j in range(N)) for n in range(N)]
    A, B = ntt(a, w, p), ntt(b, w, p)
    c = intt([x * y % p for x, y in zip(A, B)], w, p)
    print("1. NTT mod 17, N = 8, w = 2:  2^8 mod 17 =", pow(2, 8, 17))
    print("   powers of 2 mod 17:", [pow(2, k, 17) for k in range(8)])
    print("   a =", a, " b =", b)
    print("   NTT(a) =", A)
    print("   NTT(b) =", B)
    print("   product, inverted =", c, " direct convolution =", direct)
    assert c == direct

# ---------------------------------------------------------------- 2. coprime sampling on a line
def section2():
    def gapfree(S):
        D = {a - b for a in S for b in S}
        n = 0
        while all(d in D for d in range(-n - 1, n + 2)):
            n += 1
        return n
    P = [4 * i for i in range(6)]       # 6 sensors, spacing 4
    Q = [3 * j for j in range(4)]       # 4 sensors, spacing 3
    S = sorted(set(P + Q))
    n = gapfree(S)
    print("\n2. sensors", S, f"({len(S)} sensors)")
    print("   differences covered without gaps: -%d .. %d" % (n, n), f"({2 * n + 1} values)")
    print("   a full row of %d sensors: -%d .. %d (%d values)" % (len(S), len(S) - 1, len(S) - 1, 2 * len(S) - 1))

# ---------------------------------------------------------------- 3. whole-number rotors
def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)

def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])

def rotor_matrix(q):
    """Rotation v -> R v R~ / |R|^2 as a 3 x 3 matrix (rational entries, given as numerator / |R|^2)."""
    n = sum(c * c for c in q)
    M = np.zeros((3, 3), dtype=object)
    for i in range(3):
        e = [0, 0, 0, 0]; e[i + 1] = 1
        v = qmul(qmul(q, tuple(e)), qconj(q))
        for j in range(3):
            M[j, i] = v[j + 1]
    return M, n

def rotors(p):
    """Rotors of size p (p = 1 mod 4): a odd and positive, b, c, d even. There are p + 1."""
    out = []
    r = int(p ** 0.5) + 1
    for q in itertools.product(range(-r, r + 1), repeat=4):
        if sum(c * c for c in q) == p and q[0] % 2 == 1 and q[0] > 0 and all(c % 2 == 0 for c in q[1:]):
            out.append(q)
    return out

def section3():
    p = 5
    Rs = rotors(p)
    print("\n3. rotors of size 5:", Rs, f"({len(Rs)} = p + 1)")
    print("   number of rotors of size p (a odd > 0, b c d even):", {q: len(rotors(q)) for q in (5, 13, 17, 29)})
    # R = 1 + 2 e12 is the quaternion (1, 0, 0, 2) in the convention e23, e31, e12 -> i, j, k
    M, n = rotor_matrix((1, 0, 0, 2))
    print("   R = 1 + 2 e12: matrix x %d =" % n, M.tolist(), " cos =", M[0, 0], "/", n)
    print("   angle = %.4f degrees" % np.degrees(np.arctan2(int(M[1, 0]), int(M[0, 0]))))
    M2, n2 = rotor_matrix(qmul((1, 0, 0, 2), (1, 2, 0, 0)))
    print("   (1 + 2 e12)(1 + 2 e23): matrix x %d =" % n2, M2.tolist())
    return Rs

# ---------------------------------------------------------------- 4. averaging operator on harmonics
def sph_basis(l, pts):
    th = np.arccos(np.clip(pts[:, 2], -1, 1))
    ph = np.arctan2(pts[:, 1], pts[:, 0])
    return np.stack([sph_harm_y(l, m, th, ph) for m in range(-l, l + 1)], axis=1)

def rep(l, mats, pts):
    """D(g) on degree-l harmonics, by least squares: Y(g^-1 x) = sum D Y(x)."""
    Y = sph_basis(l, pts)
    pinv = np.linalg.pinv(Y)
    return [pinv @ sph_basis(l, pts @ g) for g in mats]  # rows x -> g^T x = g^-1 x

def avg_norm(l, mats, pts):
    T = sum(rep(l, mats, pts)) / len(mats)
    return np.max(np.abs(np.linalg.eigvals(T)))

def section4(Rs):
    pts = rng.normal(size=(4000, 3)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    mats = []
    for q in Rs:
        M, n = rotor_matrix(q)
        mats.append(M.astype(float) / n)
    bound = 2 * np.sqrt(5) / 6
    rand = Rotation.random(3, random_state=7).as_matrix()
    rmats = list(rand) + [g.T for g in rand]      # three random rotations and their inverses
    print("\n4. largest eigenvalue of the average over the 6 rotors, on harmonics of degree l")
    print("   bound 2 sqrt5 / 6 = %.4f" % bound)
    print("   l     rotors   random (3 + inverses)")
    for l in range(1, 13):
        print("   %2d   %.4f   %.4f" % (l, avg_norm(l, mats, pts), avg_norm(l, rmats, pts)))
    return mats

# ---------------------------------------------------------------- 5. quadrature
def words(mats, k):
    """All reduced words of length <= k in the six rotors (inverse pairs: q and its conjugate)."""
    n = len(mats)
    inv = [min(range(n), key=lambda j: np.abs(mats[i] @ mats[j] - np.eye(3)).max()) for i in range(n)]
    out = [(np.eye(3), None)]
    layer = [(np.eye(3), None)]
    for _ in range(k):
        new = []
        for g, last in layer:
            for i in range(n):
                if last is not None and i == inv[last]:
                    continue
                new.append((mats[i] @ g, i))
        out += new
        layer = new
    return [g for g, _ in out]

def quad_error(pts, L):
    return max(np.linalg.norm(sph_basis(l, pts).mean(axis=0)) for l in range(1, L + 1))

def fibonacci(N):
    i = np.arange(N) + 0.5
    z = 1 - 2 * i / N
    phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1)

def section5(mats):
    x0 = np.array([0.36, 0.48, 0.8])            # a starting direction (3/5 4/5 scaled, exact rational)
    x0 /= np.linalg.norm(x0)
    print("\n5. quadrature: worst |mean of Y_lm| over l = 1..L, point sets of equal size")
    print("   k   points   L   rotor words   random (mean of 20)   Fibonacci spiral")
    for k in (2, 3, 4):
        pts = np.array([g @ x0 for g in words(mats, k)])
        N = len(pts)
        for L in (2, 4, 8):
            er = quad_error(pts, L)
            rr = np.mean([quad_error(_unit(rng.normal(size=(N, 3))), L) for _ in range(20)])
            fb = quad_error(fibonacci(N), L)
            print("   %d   %5d   %d   %.4f        %.4f                %.4f" % (k, N, L, er, rr, fb))

def _unit(v):
    return v / np.linalg.norm(v, axis=1, keepdims=True)

# ---------------------------------------------------------------- 6. Cl(3,0) mod 13 splits
BLADES = [(), (1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]

def blade_mul(A, B):
    s, lst = 1, list(A) + list(B)
    # bubble sort, counting swaps; e_i e_i = +1
    for i in range(len(lst)):
        for j in range(len(lst) - 1 - i):
            if lst[j] > lst[j + 1]:
                lst[j], lst[j + 1] = lst[j + 1], lst[j]; s = -s
    out = []
    for x in lst:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return s, tuple(out)

def cl3_mul(a, b, p):
    c = [0] * 8
    for i, A in enumerate(BLADES):
        for j, B in enumerate(BLADES):
            s, C = blade_mul(A, B)
            c[BLADES.index(C)] = (c[BLADES.index(C)] + s * a[i] * b[j]) % p
    return c

def pauli(i, p):
    s1 = np.array([[0, 1], [1, 0]], dtype=object)
    s2 = np.array([[0, -i], [i, 0]], dtype=object) % p
    s3 = np.array([[1, 0], [0, -1]], dtype=object) % p
    return {(): np.eye(2, dtype=object), (1,): s1, (2,): s2, (3,): s3}

def phi(a, i, p):
    S = pauli(i, p)
    M = np.zeros((2, 2), dtype=object)
    for c, B in zip(a, BLADES):
        G = np.eye(2, dtype=object)
        for e in B:
            G = G.dot(S[(e,)])
        M = (M + c * G) % p
    return M

def section6():
    p, i = 13, 5
    assert i * i % p == p - 1
    ok = 0
    for _ in range(200):
        a = list(rng.integers(0, p, 8)); b = list(rng.integers(0, p, 8))
        c = cl3_mul(a, b, p)
        for ii in (i, p - i):
            assert (phi(c, ii, p) == phi(a, ii, p).dot(phi(b, ii, p)) % p).all()
        ok += 1
    # injective: the 8 basis blades map to 8 independent pairs of matrices
    rows = []
    for k in range(8):
        e = [0] * 8; e[k] = 1
        rows.append([int(v) for v in list(phi(e, i, p).flatten()) + list(phi(e, p - i, p).flatten())])
    r = _rank_mod(rows, p)
    print("\n6. Cl(3,0) mod 13, i = 5 (5^2 = -1 mod 13): products agree in both blocks for", ok, "random pairs;",
          "rank of the map =", r)
    print("   e123 maps to", phi([0] * 7 + [1], i, p).tolist(), "and", phi([0] * 7 + [1], p - i, p).tolist())
    print("   multiplications per product: term by term 64; two 2 x 2 blocks 2 x 8 = 16; with Strassen 2 x 7 = 14")

def _rank_mod(rows, p):
    M = [list(r) for r in rows]; rank = 0
    for c in range(len(M[0])):
        piv = next((k for k in range(rank, len(M)) if M[k][c] % p), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][c], -1, p)
        M[rank] = [v * inv % p for v in M[rank]]
        for k in range(len(M)):
            if k != rank and M[k][c] % p:
                f = M[k][c]
                M[k] = [(v - f * w) % p for v, w in zip(M[k], M[rank])]
        rank += 1
    return rank

# ---------------------------------------------------------------- 7. rotor transform of length p + 1
def qmul_p(a, b, p):
    return tuple(c % p for c in qmul(a, b))

def qpow_p(a, n, p):
    r = (1, 0, 0, 0)
    for _ in range(n):
        r = qmul_p(r, a, p)
    return r

def section7():
    p, N = 5, 6
    found = None
    for q in itertools.product(range(p), repeat=4):
        if sum(c * c for c in q) % p != 1:
            continue
        if qpow_p(q, N, p) == (1, 0, 0, 0) and all(qpow_p(q, k, p) != (1, 0, 0, 0) for k in range(1, N)):
            found = q; break
    R = found
    print("\n7. rotor of size 1 mod 5 with R^6 = 1, no lower power 1: R =", R, "(a + b e23 + c e31 + d e12)")
    print("   powers:", [qpow_p(R, k, p) for k in range(N)])
    print("   no scalar w mod 5 has order 6 (orders of 1..4):", [min(k for k in range(1, 5) if pow(w, k, 5) == 1) for w in range(1, 5)])
    # transform of scalar sequences: X_k = sum_j x_j R^(jk); convolution theorem
    def T(x, R):
        return [tuple(sum(x[j] * qpow_p(R, j * k % N, p)[t] for j in range(N)) % p for t in range(4)) for k in range(N)]
    a = [1, 2, 3, 0, 0, 0]; b = [4, 1, 0, 0, 0, 0]
    direct = [sum(a[j] * b[(n - j) % N] for j in range(N)) % p for n in range(N)]
    A, B = T(a, R), T(b, R)
    C = [qmul_p(x, y, p) for x, y in zip(A, B)]
    Cd = T(direct, R)
    print("   a =", a, " b =", b, " convolution mod 5 =", direct)
    print("   transform(a) x transform(b) equals transform(convolution):", C == Cd)
    # inverse
    Rinv = qpow_p(R, N - 1, p)
    Ninv = pow(N, -1, p)
    inv = []
    for j in range(N):
        s = (0, 0, 0, 0)
        for k in range(N):
            s = tuple((u + v) % p for u, v in zip(s, qmul_p(Cd[k], qpow_p(Rinv, j * k % N, p), p)))
        inv.append(tuple(Ninv * v % p for v in s))
    print("   inverse transform of the product:", [v[0] for v in inv], " (vector parts", {v[1:] for v in inv}, ")")
    assert [v[0] for v in inv] == direct

# ---------------------------------------------------------------- 8. coprime sampling in the plane
def section8():
    """Sensors at (2 + i) z, z in a 4 x 5 box, and at (2 - i) w, w in a 5 x 8 box (the rotor 2 + e12 and its
    reverse acting on the plane). Box sizes from a search over boxes up to 5 x 5 and 8 x 8."""
    def gapfree(S):
        D = {a - b for a in S for b in S}
        r = 0
        while all(complex(x, y) in D for x in range(-r - 1, r + 2) for y in range(-r - 1, r + 2)):
            r += 1
        return 2 * r + 1
    pi, pib = complex(2, 1), complex(2, -1)
    S = {pi * complex(a, b) for a in range(4) for b in range(5)} | {pib * complex(a, b) for a in range(5) for b in range(8)}
    print("\n8. plane: sensors (2 + i) z, z in 4 x 5, and (2 - i) w, w in 5 x 8:", len(S), "sensors")
    print("   gap-free square of differences: %d x %d" % (gapfree(S), gapfree(S)))
    for n in (7, 8):
        F = {complex(x, y) for x in range(n) for y in range(n)}
        print("   full %d x %d array: %d sensors, gap-free %d x %d" % (n, n, n * n, gapfree(F), gapfree(F)))

if __name__ == "__main__":
    section1(); section2()
    Rs = section3()
    mats = section4(Rs)
    section5(mats)
    section6(); section7(); section8()
