"""A small geometric-algebra helper for meshes in any dimension.

A basis k-vector is a bitmask: bit i set means e_i is a factor (e_1 e_3 in 4D is 0b0101).
The cells at a site of a cubic mesh in n dimensions are the 2^n basis k-vectors:
vertices (1), edges (e_i), faces (e_i e_j), and so on up to the pseudoscalar e_1 ... e_n.

    sign_mul(a, b, sig)        sign and bitmask of the product of two basis k-vectors
    left(n, a, sig)            2^n x 2^n array of left multiplication by basis k-vector a
    wedge(n, i), contract(n, i, sig)   the two halves of left multiplication by e_i
    nabla(n, steps, sig, turns)        the mesh derivative on a wave:
        sum over directions of  wedge_i (X_i U_i - 1)  +  contract_i (1 - 1/(X_i U_i))
        coboundary (flux through a cell's boundary) + boundary (the same on the dual mesh).
        turns: optional d x d arrays U_i acting on an internal index (a gauge field).

Arrays are sympy matrices, so entries can be symbols, whole numbers or numbers modulo p.
"""
import sympy as sp


def sign_mul(a, b, sig):
    """product of basis k-vectors a and b (bitmasks); sig[i] = e_i squared. Returns (sign, mask)."""
    s = 1
    t = a >> 1
    while t:                                   # count swaps needed to sort the factors
        if bin(t & b).count("1") % 2:
            s = -s
        t >>= 1
    common = a & b
    i = 0
    while common:
        if common & 1:
            s *= sig[i]
        common >>= 1
        i += 1
    return s, a ^ b


def left(n, a, sig=None):
    sig = sig or [1] * n
    Mx = sp.zeros(2 ** n)
    for b in range(2 ** n):
        s, c = sign_mul(a, b, sig)
        Mx[c, b] = s
    return Mx


def wedge(n, i, sig=None):
    """e_i wedge: raises a k-cell to a (k+1)-cell (zero if e_i is already a factor)."""
    L = left(n, 1 << i, sig)
    for b in range(2 ** n):
        if b >> i & 1:
            L[:, b] = sp.zeros(2 ** n, 1)
    return L


def contract(n, i, sig=None):
    """e_i contracted in: lowers a k-cell to a (k-1)-cell."""
    L = left(n, 1 << i, sig)
    for b in range(2 ** n):
        if not b >> i & 1:
            L[:, b] = sp.zeros(2 ** n, 1)
    return L


def nabla(n, steps, sig=None, turns=None):
    d = turns[0].shape[0] if turns else 1
    out = sp.zeros(2 ** n * d)
    for i in range(n):
        U = turns[i] if turns else sp.eye(1)
        T = steps[i] * U
        out += sp.kronecker_product(wedge(n, i, sig), T - sp.eye(d))
        out += sp.kronecker_product(contract(n, i, sig), sp.eye(d) - T.inv())
    return out


def grade(a):
    return bin(a).count("1")


if __name__ == "__main__":
    for n in (1, 2, 3, 4):
        Xs = sp.symbols(f"X1:{n + 1}")
        D = nabla(n, Xs)
        lap = sum(x + 1 / x - 2 for x in Xs)
        ok = sp.simplify(D * D - lap * sp.eye(2 ** n)) == sp.zeros(2 ** n)
        I = left(n, 2 ** n - 1)
        cob = lambda xs: sum((wedge(n, i) * (xs[i] - 1) for i in range(n)), sp.zeros(2 ** n))
        bnd = sum((contract(n, i) * (1 - 1 / Xs[i]) for i in range(n)), sp.zeros(2 ** n))
        inv = [1 / x for x in Xs]
        dual = any(sp.simplify(I.inv() * cob(inv) * I - s * bnd) == sp.zeros(2 ** n) for s in (1, -1))
        mirror = any(sp.simplify(I * D * I.inv() - s * nabla(n, inv)) == sp.zeros(2 ** n) for s in (1, -1))
        kinds = [sum(1 for a in range(2 ** n) if grade(a) == k) for k in range(n + 1)]
        print(f"n = {n}: cells per site {kinds};  nabla^2 = sum(X + 1/X - 2) on every cell: {ok};"
              f"  boundary = I^-1 coboundary(1/X) I up to sign: {dual};  I nabla(X) I^-1 = +-nabla(1/X): {mirror}")
