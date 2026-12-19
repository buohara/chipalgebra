"""The colour triplet on the 4D mesh: where each object sits, three fixed backgrounds, their equations, the checks.

Objects (GA, primal/dual).
    field   a multivector with three colour components on every cell: 16 cells per site (1 vertex, 4 edges,
            6 faces, 4 volumes, 1 four-volume) times 3 colours = 48 parts per site
    turn    an SU(3) matrix U_i on every edge of direction i (the same on every site: a fixed background)
    flux    the product of the turns round a face, U_i U_j U_i^-1 U_j^-1, on every face of the plane ij

Operator on a wave with step factors X_1..X_4 (ga.nabla with turns): with T_i = X_i U_i,

    nabla = sum_i  wedge_i (T_i - 1)  +  contract_i (1 - 1/T_i)

wedge_i takes a cell to the cell one grade up (coboundary), contract_i one grade down (boundary on the dual).
The field equation is  nabla^2 psi = m^2 psi,  M = 8 + m^2  (the free field: u_1 + u_2 + u_3 + u_4 = M).

    nabla^2 =   sum_i (T_i + 1/T_i - 2)                 on every cell: the second difference with turns
              + sum_(i<j) wedge_i wedge_j [T_i, T_j]              vertex -> face: the flux
              + sum_(i<j) contract_i contract_j [1/T_i, 1/T_j]    face -> vertex
              - sum_(i!=j) wedge_i contract_j [T_i, 1/T_j]        cell -> cell of the same grade

Two equations per background, both whole-number polynomials in s, u_i = X_i + 1/X_i:
    vertex block (a named check)   the first line alone on the three colours of the vertex
    all cells (the field)          the whole operator on the 48 parts
A direction with turn 1 enters only through s:  s = M - (sum of u_i over the directions with turn 1).

Backgrounds.
    A  octahedral       quarter turns of the cube about x, y, z on directions 1, 2, 3; none on 4
    B  clock and shift  shift S on direction 1, clock C = diag(1, w, w^2) on direction 2; none on 3, 4
    C  mixed            S, C and the half turn diag(1, -1, -1) on directions 1, 2, 3; none on 4

Run from the repository root:  python3 mining/strong-su3/equations.py      (about 1 minute)
Writes all_cells_A.txt (the all-cells equation of background A as a polynomial for PARI).
"""
import itertools
import os
import random
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "experiments", "mesh_lfunction"))
import ga  # noqa: E402

w = sp.Symbol("w")                      # a cube root of unity: w^2 + w + 1 = 0
X = sp.symbols("X1:5")
u = sp.symbols("u1:5")
s, M = sp.symbols("s M")
I3 = sp.eye(3)
S = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
C = sp.diag(1, w, -1 - w)
Rx = sp.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
Ry = sp.Matrix([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
Rz = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
Dh = sp.diag(1, -1, -1)
BACKGROUNDS = {"A": [Rx, Ry, Rz, I3], "B": [S, C, I3, I3], "C": [S, C, Dh, I3], "free": [I3, I3, I3, I3]}
NAMES = {"A": "octahedral", "B": "clock and shift", "C": "mixed", "free": "no turns"}


def red(e):
    """reduce a polynomial in w modulo w^2 + w + 1"""
    return sp.expand(sp.rem(sp.expand(e), w ** 2 + w + 1, w))


def dagger(U):
    """inverse of a unitary matrix with entries in Z[w]: transpose, w -> w^2"""
    return U.T.applyfunc(lambda e: red(e.subs(w, -1 - w)))


def mulw(*Ms):
    out = Ms[0]
    for m in Ms[1:]:
        out = (out * m).applyfunc(red)
    return out


# ------------------------------------------------------------------ exact arithmetic modulo a large prime
P = next(p for p in range(10 ** 6, 2 * 10 ** 6) if p % 12 == 1 and sp.isprime(p))
wP = next(pow(g, (P - 1) // 3, P) for g in range(2, 50) if pow(g, (P - 1) // 3, P) != 1)
iP = next(pow(g, (P - 1) // 4, P) for g in range(2, 50) if pow(g, (P - 1) // 2, P) != 1)


def modm(U):
    return np.array(U.applyfunc(lambda e: sp.Integer(sp.expand(e.subs(w, wP))) % P).tolist(), dtype=np.int64)


def inv3(A):
    """inverse of a 3 x 3 array modulo P"""
    Ms = sp.Matrix(A.tolist())
    return np.array((Ms.adjugate() * pow(int(Ms.det()) % P, -1, P)).applyfunc(lambda e: e % P).tolist(), dtype=np.int64)


def det_mod(A):
    A = A.copy() % P
    n, d = A.shape[0], 1
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r, c]), None)
        if piv is None:
            return 0
        if piv != c:
            A[[c, piv]] = A[[piv, c]]
            d = -d
        d = d * int(A[c, c]) % P
        A[c] = A[c] * pow(int(A[c, c]), -1, P) % P
        for r in range(c + 1, n):
            if A[r, c]:
                A[r] = (A[r] - A[r, c] * A[c]) % P
    return d % P


WEDGE = [np.array(ga.wedge(4, i).tolist(), dtype=np.int64) for i in range(4)]
CONTRACT = [np.array(ga.contract(4, i).tolist(), dtype=np.int64) for i in range(4)]


def nabla_mod(turns, xs):
    """the 48 x 48 operator modulo P; turns: four 3 x 3 arrays modulo P; xs: four step factors"""
    out = np.zeros((48, 48), dtype=np.int64)
    one = np.eye(3, dtype=np.int64)
    Ts = []
    for i in range(4):
        T = xs[i] * turns[i] % P
        Ti = inv3(T)
        Ts.append((T, Ti))
        out += np.kron(WEDGE[i], (T - one) % P) + np.kron(CONTRACT[i], (one - Ti) % P)
    return out % P, Ts


def mm(A, B):
    return (A % P) @ (B % P) % P


def sample():
    return [random.randrange(2, P) for _ in range(4)]


def uval(x):
    return (x + pow(x, -1, P)) % P


# ------------------------------------------------------------------ symbolic pieces
def dickson(k, x):
    """X^k + X^-k as a polynomial in x = X + 1/X"""
    a, b = sp.Integer(2), x
    if k == 0:
        return a
    for _ in range(k - 1):
        a, b = b, sp.expand(x * b - a)
    return b


def to_u(expr, n, shift):
    """a Laurent polynomial in X_1..X_n (exponents within +-shift) that is unchanged by every X_i -> 1/X_i,
    written in u_i = X_i + 1/X_i; None if it is not unchanged"""
    Pn = sp.Poly(sp.expand(expr * sp.prod([X[i] ** shift for i in range(n)])), *X[:n])
    terms = {tuple(m - shift for m in mon): c for mon, c in Pn.terms()}
    out = 0
    for exps, c in terms.items():
        if any(e < 0 for e in exps):
            continue
        for signs in itertools.product(*[((1, -1) if e else (1,)) for e in exps]):
            if sp.expand(terms.get(tuple(sg * e for sg, e in zip(signs, exps)), 0) - c) != 0:
                return None
        out += c * sp.prod([dickson(e, u[i]) if e else 1 for i, e in enumerate(exps)])
    return sp.expand(out)


def vertex_equation(turns):
    """the vertex block: s minus the sum of T_i + 1/T_i over the directions with a turn, as a polynomial in s, u"""
    n = max(i + 1 for i in range(4) if turns[i] != I3) if any(t != I3 for t in turns) else 0
    K = s * I3
    for i in range(n):
        K -= X[i] * turns[i] + dagger(turns[i]) / X[i]
    d = red(sp.expand(K.det()))
    return (to_u(d, n, 3) if n else d), n


def pari_matrix(Mx):
    return "[" + ";".join(",".join(str(sp.expand(Mx[i, j])).replace("**", "^") for j in range(Mx.cols))
                           for i in range(Mx.rows)) + "]"


def all_cells_pari(turns, n):
    """the all-cells equation on the n directions that carry turns: the determinant of (s - 2n) - nabla^2 on the
    even cells (vertex and faces), times (X_1 .. X_n)^(3 * number of even cells). Left in PARI as `d`."""
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    Y = sp.symbols("Y1:5")
    D = sp.zeros(2 ** n * 3)
    for i in range(n):
        D += sp.kronecker_product(ga.wedge(n, i), X[i] * turns[i] - I3)
        D += sp.kronecker_product(ga.contract(n, i), I3 - Y[i] * dagger(turns[i]))
    even = [3 * a + c for a in range(2 ** n) if ga.grade(a) % 2 == 0 for c in range(3)]
    odd = [3 * a + c for a in range(2 ** n) if ga.grade(a) % 2 == 1 for c in range(3)]
    assert D.extract(even, even).is_zero_matrix and D.extract(odd, odd).is_zero_matrix    # nabla changes the grade by one
    Q = (D.extract(even, odd) * D.extract(odd, even)).applyfunc(sp.expand)
    scale = sp.prod(X[:n])
    K = ((s - 2 * n) * sp.eye(len(even)) - Q).applyfunc(
        lambda e: sp.expand(sp.expand(e.subs({Y[i]: 1 / X[i] for i in range(n)})) * scale))
    for name in [f"X{i + 1}" for i in range(n)] + ["s"]:
        pari(name)
    pari("w=Mod(t,t^2+t+1)")
    pari(f"K={pari_matrix(K)};")
    pari("d=lift(matdet(K));")
    return pari, len(even)


def main():
    random.seed(1)
    print("1. Where each object sits")
    kinds = [sum(1 for a in range(16) if ga.grade(a) == k) for k in range(5)]
    print(f"   cells per site by grade: {kinds}; with three colours the field has {16 * 3} parts per site")
    print("   a turn on each of the 4 edge directions; a flux on each of the 6 face directions")

    print("\n2. Backgrounds and their fluxes (product of the turns round the face ij)")
    for key in ("A", "B", "C"):
        U = BACKGROUNDS[key]
        print(f"   {key} ({NAMES[key]}): determinants {[red(t.det()) for t in U]}, unitary "
              f"{all(mulw(t, dagger(t)) == I3 for t in U)}")
        for i, j in itertools.combinations(range(4), 2):
            F = mulw(U[i], U[j], dagger(U[i]), dagger(U[j]))
            tr = red(F.trace())
            if F == I3:
                kind = "none"
            elif F == w * I3 or F == (-1 - w) * I3:
                kind = "one third of a unit, in the centre: " + ("w" if F == w * I3 else "w^2") + " times 1"
            else:
                order = next(k for k in range(1, 13) if mulw(*[F] * k) == I3)
                kind = f"not in the centre: a turn of order {order} (trace {tr})"
            print(f"      face {i + 1}{j + 1}: {kind}")

    print("\n3. nabla^2 = second difference with turns + flux terms (48 x 48, modulo the prime %d, random step factors)" % P)
    for key in ("A", "B", "C"):
        ok = 0
        for _ in range(3):
            xs = sample()
            N, Ts = nabla_mod([modm(t) for t in BACKGROUNDS[key]], xs)
            lap = sum((T + Ti - 2 * np.eye(3, dtype=np.int64)) for T, Ti in Ts) % P
            rhs = np.kron(np.eye(16, dtype=np.int64), lap)
            for i, j in itertools.combinations(range(4), 2):
                (Ti, Tii), (Tj, Tji) = Ts[i], Ts[j]
                rhs += np.kron(mm(WEDGE[i], WEDGE[j]), (mm(Ti, Tj) - mm(Tj, Ti)) % P)
                rhs += np.kron(mm(CONTRACT[i], CONTRACT[j]), (mm(Tii, Tji) - mm(Tji, Tii)) % P)
            for i, j in itertools.permutations(range(4), 2):
                (Ti, Tii), (Tj, Tji) = Ts[i], Ts[j]
                rhs -= np.kron(mm(WEDGE[i], CONTRACT[j]), (mm(Ti, Tji) - mm(Tji, Ti)) % P)
            ok += bool(np.all((mm(N, N) - rhs) % P == 0))
        print(f"   {key}: {ok} of 3 points")

    print("\n4. Vertex block (named check): the equation in s and u_i = X_i + 1/X_i")
    veq = {}
    for key in ("free", "A", "B", "C"):
        eq, n = vertex_equation(BACKGROUNDS[key])
        veq[key] = eq
        rest = " - ".join(f"u{i + 1}" for i in range(n, 4))
        print(f"   {key}: s = M - {rest}" if n < 4 else f"   {key}: s = M")
        print(f"      {sp.factor(eq) if key == 'free' else eq} = 0")
    g = s ** 3 - 6 * s
    T3 = lambda x: x ** 3 - 3 * x
    print("   B is  s^3 - 6s = (X1^3 + 1/X1^3) + (X2^3 + 1/X2^3):", sp.expand(veq["B"] - (g - T3(u[0]) - T3(u[1]))) == 0)
    e1, e2, e3 = u[0] + u[1] + u[2], u[0] * u[1] + u[0] * u[2] + u[1] * u[2], u[0] * u[1] * u[2]
    formA = (s - u[0]) * (s - u[1]) * (s - u[2]) + sum((s - u[i]) * (u[i] ** 2 - 4) for i in range(3))
    print("   A is  (s-u1)(s-u2)(s-u3) + sum_i (s-u_i)(u_i^2 - 4):", sp.expand(veq["A"] - formA) == 0)

    print("\n5. All cells (the field)")
    t0 = time.time()
    pari, m = all_cells_pari(BACKGROUNDS["B"], 2)
    pari("t12=X1^3+1/X1^3+X2^3+1/X2^3; phiB=t12^2-(2*s^3-21*s)*t12+s^6-21*s^4+117*s^2-108;")
    print(f"   B: even cells of the plane 12 (vertex, face) x 3 colours = {m}; the determinant equals")
    print("      tau^2 - (2 s^3 - 21 s) tau + s^6 - 21 s^4 + 117 s^2 - 108,  tau = X1^3 + 1/X1^3 + X2^3 + 1/X2^3:",
          bool(pari("d == phiB*(X1*X2)^6")))
    print("      the same as (2 tau - 2 s^3 + 21 s)^2 = 27 (16 - s^2):",
          bool(pari("4*phiB == (2*t12-2*s^3+21*s)^2 - 27*(16-s^2)")))
    print("      it does not split over the fractions (27 (16 - s^2) is not a square); s = M - u3 - u4")
    pari, m = all_cells_pari(BACKGROUNDS["A"], 3)
    open(os.path.join(HERE, "all_cells_A.txt"), "w").write(str(pari("d")) + "\n")
    degs = [str(pari(f"apply(x->poldegree(x,s), factor(subst(subst(subst(d,X1,{a}),X2,{b}),X3,{c}))[,1]~)"))
            for a, b, c in ((2, 3, 5), (3, 7, 11), (2, 5, -7))]
    pts = {1: "subst(subst(d,X2,3),X3,5)", 2: "subst(subst(d,X1,2),X3,5)", 3: "subst(subst(d,X1,2),X2,3)"}
    sym = all(bool(pari(f"e={pts[i]}; subst(e,X{i},1/X{i})*X{i}^24 == e")) for i in (1, 2, 3))
    print(f"   A: even cells of the directions 123 (vertex, three faces) x 3 colours = {m}; degree in s "
          f"{pari('poldegree(d,s)')}, degree {pari('poldegree(d,X1)')} in X1 after clearing denominators")
    print(f"      degrees in s of its factors at three whole-number points (X1, X2, X3): {degs}: it does not split")
    print(f"      unchanged by every X_i -> 1/X_i (the other two step factors set to whole numbers): {sym};  s = M - u4;  written to all_cells_A.txt  ({time.time() - t0:.0f} s)")
    pari("u1=X1+1/X1;u2=X2+1/X2;u3=X3+1/X3;")
    print("      the vertex-block equation of A is not a factor of it:",
          not bool(pari("vn=numerator((s-u1)*(s-u2)*(s-u3)+(s-u1)*(u1^2-4)+(s-u2)*(u2^2-4)+(s-u3)*(u3^2-4)); "
                        "subst(subst(subst(d,X1,2),X2,3),X3,5) % subst(subst(subst(vn,X1,2),X2,3),X3,5) == 0")))

    print("\n6. Checks before counting (48 x 48, modulo the prime %d, random step factors and M)" % P)
    rnd = lambda: random.randrange(2, P)
    # 6a. no turns: (u1 + u2 + u3 + u4 - M)^48, and the vertex block is the cube
    ok = 0
    for _ in range(3):
        xs, Mv = sample(), rnd()
        N, _ = nabla_mod([np.eye(3, dtype=np.int64)] * 4, xs)
        lhs = det_mod(((Mv - 8) * np.eye(48, dtype=np.int64) - mm(N, N)) % P)
        ok += lhs == pow((Mv - sum(uval(x) for x in xs)) % P, 48, P)
    print(f"   turns set to 1: the all-cells equation is (M - u1 - u2 - u3 - u4)^48: {ok} of 3 points;"
          f" the vertex block is {sp.factor(veq['free'])} with s = M")
    print("   sign and limit: the uniform wave X_i = 1 solves the free equation at M = 8, the field without mass")
    # 6b. the all-cells equations against the 48 x 48 operator
    phiB = lambda sv, tau: (tau * tau - (2 * sv ** 3 - 21 * sv) * tau + sv ** 6 - 21 * sv ** 4 + 117 * sv ** 2 - 108) % P
    ok = 0
    for _ in range(3):
        xs, Mv = sample(), rnd()
        N, _ = nabla_mod([modm(t) for t in BACKGROUNDS["B"]], xs)
        lhs = det_mod(((Mv - 8) * np.eye(48, dtype=np.int64) - mm(N, N)) % P)
        sv = (Mv - uval(xs[2]) - uval(xs[3])) % P
        tau = (pow(xs[0], 3, P) + pow(xs[0], -3, P) + pow(xs[1], 3, P) + pow(xs[1], -3, P)) % P
        ok += lhs == pow(phiB(sv, tau), 8, P)
    print(f"   B: the 48 x 48 determinant is the eighth power of the all-cells equation: {ok} of 3 points")
    ok = 0
    for _ in range(3):
        xs, Mv = sample(), rnd()
        N, _ = nabla_mod([modm(t) for t in BACKGROUNDS["A"]], xs)
        lhs = det_mod(((Mv - 8) * np.eye(48, dtype=np.int64) - mm(N, N)) % P)
        sv = (Mv - uval(xs[3])) % P
        val = int(pari(f"lift(subst(subst(subst(subst(d,X1,Mod({xs[0]},{P})),X2,Mod({xs[1]},{P})),X3,Mod({xs[2]},{P})),s,Mod({sv},{P}))"
                       f"/Mod({xs[0] * xs[1] * xs[2] % P},{P})^12)"))
        ok += lhs == pow(val, 4, P)
    print(f"   A: the 48 x 48 determinant is the fourth power of the all-cells equation: {ok} of 3 points")
    # 6c. conjugation by one fixed SU(3) matrix
    G0 = -np.array([[1, 2, 2], [2, 1, -2], [2, -2, 1]], dtype=np.int64) * pow(3, -1, P) % P     # a rotation with entries in thirds
    G1 = np.diag([iP, iP, P - 1]).astype(np.int64)                                                 # diag(i, i, -1)
    G = mm(mm(G1, G0), modm(C))
    Gi = inv3(G)
    for key in ("A", "B", "C"):
        ok = okv = 0
        base = [modm(t) for t in BACKGROUNDS[key]]
        conj = [mm(mm(G, t), Gi) for t in base]
        for _ in range(3):
            xs, Mv = sample(), rnd()
            dets = []
            for turns in (base, conj):
                N, Ts = nabla_mod(turns, xs)
                dets.append((det_mod(((Mv - 8) * np.eye(48, dtype=np.int64) - mm(N, N)) % P),
                             det_mod((Mv * np.eye(3, dtype=np.int64) - sum(T + Ti for T, Ti in Ts)) % P)))
            ok += dets[0][0] == dets[1][0]
            okv += dets[0][1] == dets[1][1]
        print(f"   {key}: every turn conjugated by one fixed SU(3) matrix (not a permutation, complex entries): "
              f"all cells unchanged at {ok} of 3 points, vertex block at {okv} of 3")
    # 6d. the centre: a turn times w is the step factor times w
    for key in ("A", "B", "C"):
        ok = 0
        base = [modm(t) for t in BACKGROUNDS[key]]
        for _ in range(3):
            xs, Mv = sample(), rnd()
            N1, _ = nabla_mod([wP * base[0] % P] + base[1:], xs)
            N2, _ = nabla_mod(base, [wP * xs[0] % P] + xs[1:])
            ok += bool(np.all(N1 == N2))
        print(f"   {key}: turn U_1 times w equals step factor X_1 times w: {ok} of 3 points")
    print("   B depends on X_1 and X_2 only through their cubes; this is the centre Z_3 acting on the step factors")


if __name__ == "__main__":
    main()
