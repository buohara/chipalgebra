"""Shared pieces for the counts of background B (clock and shift): tables over a field of q = p^k elements.

Background B on the 4D mesh, with s = M - u3 - u4 and tau = X1^3 + 1/X1^3 + X2^3 + 1/X2^3:
    vertex block (named check)   s^3 - 6 s = tau
    all cells (the field)        (2 tau - 2 s^3 + 21 s)^2 = 27 (16 - s^2)

Every count here is a transform over values (kb/COUNTING.md): the step factors enter through independent pieces.

    Tables(p, k)       N2[t]   pairs (X, Y) with  X + 1/X + Y + 1/Y = t                 (the free plane)
                       N31[t]  pairs with  X^3 + 1/X^3 + Y + 1/Y = t
                       N33[t]  pairs with  X^3 + 1/X^3 + Y^3 + 1/Y^3 = t               (the plane 12 of B)
                       a0, a1, a2   the three kinds of piece of N33 under the centre Z_3 x Z_3 (see split)
    vertex_counts(T)   N[M] for every M: solutions of the vertex-block equation on the 4D mesh
    cells_counts(T)    N[M] for every M: solutions of the all-cells equation on the 4D mesh
    legendre_trace(F)  a'[W] = -sum_x chi(x (x + 16)(x + W)) for every W: one transform (the trick of section 6)
    shifted_trace      the trace of y^2 = f(x) + c W for every W: one transform
    singular_counts    how many step factors make the array of the operator itself singular modulo p (a check
                       that does not use the derived equations)
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "experiments", "mesh_lfunction"))
from route import count  # noqa: E402


def primes(a, b):
    return [p for p in range(max(a, 2), b) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


class Tables:
    def __init__(self, p, k=1):
        F = self.F = count.Field(p, k)
        self.p, self.k, self.q = p, k, F.q
        x = np.arange(1, F.q)
        x3 = F.pow(x, 3)
        self.dW = np.bincount(F.add(x3, F.inv(x3)), minlength=F.q).astype(np.int64)     # values of X^3 + 1/X^3
        self.N2 = count.convolve(F, [F.c, F.c])
        self.N31 = count.convolve(F, [self.dW, F.c])
        self.N33 = count.convolve(F, [self.dW, self.dW])
        self.split()

    def split(self):
        """The centre acts on the plane 12 by X1 -> w X1 and X2 -> w X2. Its nine characters give three kinds of
        piece: a0 (trivial, once), a1 (one step factor twisted, four times), a2 (both twisted, four times).
            N33 = q - 3 - 8 e - a0 - 4 a1 - 4 a2,   e = 1 if q = 1 mod 3 (cube roots of unity in the field), else 0
        and a1 = a2 = 0 when q = 2 mod 3."""
        q = self.q
        self.a0 = q - 3 - self.N2
        if q % 3 == 1:
            a1 = self.N2 - self.N31
            a2 = 2 * self.N31 - self.N2 - self.N33 - 8
            assert not (a1 % 2).any() and not (a2 % 4).any()
            self.a1, self.a2 = a1 // 2, a2 // 4
        else:
            assert (self.N31 == self.N2).all() and (self.N33 == self.N2).all()
            self.a1 = self.a2 = np.zeros(q, dtype=np.int64)

    def g(self):
        """s^3 - 6 s for every s"""
        F = self.F
        sv = np.arange(F.q)
        return F.sub(F.pow(sv, 3), F.mul(F.num(6), sv))


def vertex_counts(T, plane=None):
    """N[M] = number of (X1..X4) with s^3 - 6 s = tau, s = M - u3 - u4; plane: the table to use for the plane 12
    (default N33, the whole count)"""
    F = T.F
    B = (T.N33 if plane is None else plane)[T.g()]
    return count.convolve(F, [B, F.c, F.c])


def cells_fibre(T, plane=None):
    """B[s] = sum over the roots tau of (2 tau - 2 s^3 + 21 s)^2 = 27 (16 - s^2) of plane[tau]"""
    F = T.F
    table = T.N33 if plane is None else plane
    sv = np.arange(F.q)
    disc = F.mul(F.num(27), F.sub(F.num(16), F.mul(sv, sv)))
    v = F.sqrt(disc)
    half = F.frac("1/2")
    base = F.sub(F.pow(sv, 3), F.mul(F.frac("21/2"), sv))
    hv = F.mul(half, v)
    out = np.zeros(F.q, dtype=np.int64)
    ok = F.chi[disc] >= 0
    out[ok] = table[F.add(base, hv)[ok]]
    two = F.chi[disc] == 1
    out[two] += table[F.sub(base, hv)[two]]
    return out


def cells_counts(T, plane=None):
    """N[M] = number of (X1..X4) that solve the all-cells equation, s = M - u3 - u4"""
    F = T.F
    return count.convolve(F, [cells_fibre(T, plane), F.c, F.c])


def legendre_trace(F, c=16):
    """a'[W] = -sum over x of chi(x (x + c)(x + W)), for every W of the field, by one transform.
    It is the trace of y^2 = x (x + c)(x + W); at W = 0 and W = c it is the trace of the singular curve (+1 or -1)."""
    z = np.arange(F.q)
    x = F.neg(z)
    phi = F.chi[F.mul(x, F.add(x, F.num(c)))]            # phi(-z)
    return -count.convolve(F, [phi, F.chi])


def shifted_trace(F, counts, shift_coeff=1):
    """b[W] = -sum over v of counts[v] chi(v + shift_coeff W): the trace of y^2 = f(x) + shift_coeff W for every W
    when counts[v] = number of x (zero included) with f(x) = v"""
    z = np.arange(F.q)
    chi_neg = F.chi[F.neg(z)]                              # chi(-z)
    # sum_v counts[v] chi(v + c W) = sum_v counts[v] chi(-( (-cW) - v)) = (counts * chi_neg)[-c W]
    conv = count.convolve(F, [counts, chi_neg])
    idx = F.neg(F.mul(F.num(shift_coeff), z))
    return -conv[idx]


def singular_counts(p, U, Ui, Ms, which):
    """for each M in Ms: the number of (X1..X4) modulo p for which the operator has a solution.
    U, Ui: the four turns and their inverses as 3 x 3 arrays modulo p.
    which = 'vertex': the array M - sum_i (T_i + 1/T_i) on the three colours of the vertex;
            'cells':  the array (M - 8) - nabla^2 on the 48 parts (16 cells x 3 colours)."""
    import ga
    import meshga
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    one = np.eye(3, dtype=np.int64)
    side = p - 1
    idx = np.arange(side ** 4, dtype=np.int64)
    xs = [(idx // side ** j) % side + 1 for j in range(4)]
    out = {M: 0 for M in Ms}
    if which == "vertex":
        K0 = sum(xs[i][:, None, None] * U[i] + inv[xs[i]][:, None, None] * Ui[i] for i in range(4)) % p
        for M in Ms:
            K = (M * one - K0) % p
            d = (K[:, 0, 0] * (K[:, 1, 1] * K[:, 2, 2] - K[:, 1, 2] * K[:, 2, 1])
                 - K[:, 0, 1] * (K[:, 1, 0] * K[:, 2, 2] - K[:, 1, 2] * K[:, 2, 0])
                 + K[:, 0, 2] * (K[:, 1, 0] * K[:, 2, 1] - K[:, 1, 1] * K[:, 2, 0])) % p
            out[M] = int(np.count_nonzero(d == 0))
        return out
    Wd = [np.array(ga.wedge(4, i).tolist(), dtype=np.int64) for i in range(4)]
    Cn = [np.array(ga.contract(4, i).tolist(), dtype=np.int64) for i in range(4)]
    for start in range(0, len(idx), 2048):
        sl = slice(start, start + 2048)
        N = np.zeros((len(idx[sl]), 48, 48), dtype=np.int64)
        for i in range(4):
            N += xs[i][sl][:, None, None] * np.kron(Wd[i], U[i]) - np.kron(Wd[i], one)
            N += np.kron(Cn[i], one) - inv[xs[i][sl]][:, None, None] * np.kron(Cn[i], Ui[i])
        N %= p
        N2 = np.rint(N.astype(np.float64) @ N.astype(np.float64)).astype(np.int64) % p
        for M in Ms:
            A = ((M - 8) * np.eye(48, dtype=np.int64) - N2) % p
            out[M] += int(np.count_nonzero(meshga.rank_mod(A, p) < 48))
    return out
