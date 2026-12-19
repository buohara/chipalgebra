"""The free spin-2 field on the flat 4D mesh, as the limit without curvature.

Cells: h_mu_nu (mu != nu) on the face spanned by directions mu and nu, h_mu_mu on vertices, and the turn of the
frame (the gauge field xi) on edges: h_mu_nu -> h_mu_nu + d_mu xi_nu + d_nu xi_mu. With the diagonal parts moved one
step along their own direction, the mesh operator is the linearised Einstein operator with
    d_mu -> k_mu = y_mu - 1   (forward difference),      contraction of an index pair with 1 / y_mu,
so that the box is sum_mu (y_mu - 2 + 1/y_mu) = sum_mu (u_mu - 2), the same as for the scalar field.
With a mass (Fierz and Pauli):   G(h)_mu_nu + (m^2 / 2) (h_mu_nu - g_mu_nu h) = 0.

Checked here modulo P = 10007 at random step factors:
    without mass, a pure turn of the frame solves the equation (the operator does not see it)
    with mass, a nonzero field exists only on the free-field equation u1 + u2 + u3 + u4 = 8 + m^2, and there
    the independent fields number 5

Run time: 5 s.   python3 spin2.py
"""
import itertools, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from curved import nullity          # noqa: E402

P = 10007
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)]


def operator(y, m2):
    """the 10 x 10 table of the massive spin-2 equation on the wave with step factors y, modulo P"""
    k = [(v - 1) % P for v in y]
    gi = [pow(int(v), -1, P) for v in y]                      # inverse metric
    K2 = sum(g * kk * kk for g, kk in zip(gi, k)) % P
    half = pow(2, -1, P)
    M = np.zeros((10, 10), dtype=np.int64)
    for col, (a, b) in enumerate(PAIRS):
        h = np.zeros((4, 4), dtype=object)
        h[a, b] = h[b, a] = 1
        tr = sum(gi[r] * h[r, r] for r in range(4)) % P
        div = [sum(gi[r] * k[r] * h[r, n] for r in range(4)) % P for n in range(4)]      # d^rho h_rho_n
        ddh = sum(gi[n] * k[n] * div[n] for n in range(4)) % P
        R = (ddh - K2 * tr) % P
        for row, (mu, nu) in enumerate(PAIRS):
            ric = half * (k[mu] * div[nu] + k[nu] * div[mu] - K2 * h[mu, nu] - k[mu] * k[nu] * tr)
            g = int(y[mu]) if mu == nu else 0
            M[row, col] = (ric - half * g * R + half * m2 * (h[mu, nu] - g * tr)) % P
    return M


def on_shell(rng, m2):
    """random step factors on u1 + u2 + u3 + u4 = 8 + m^2 modulo P"""
    while True:
        y = [int(v) for v in rng.integers(2, P, size=3)]
        u4 = (8 + m2 - sum(v + pow(v, -1, P) for v in y)) % P
        d = (u4 * u4 - 4) % P
        if pow(d, (P - 1) // 2, P) == 1:
            s = next(x for x in range(1, P) if x * x % P == d) if P < 20000 else None
            y4 = (u4 + s) * pow(2, -1, P) % P
            if y4 not in (0, 1):
                return y + [y4]


if __name__ == "__main__":
    rng = np.random.default_rng(1)
    res = {}
    # a pure turn of the frame, without mass
    ok = 0
    for _ in range(20):
        y = [int(v) for v in rng.integers(2, P, size=4)]
        M = operator(y, 0)
        k = [(v - 1) % P for v in y]
        xi = [int(v) for v in rng.integers(1, P, size=4)]
        h = np.array([(k[a] * xi[b] + k[b] * xi[a]) % P for a, b in PAIRS], dtype=object)
        ok += not any(int(v) % P for v in (M.astype(object) @ h))
    res["pure_turn_solves_massless"] = f"{ok} of 20"
    gen = [nullity(operator([int(v) for v in rng.integers(2, P, size=4)], 0), P) for _ in range(20)]
    res["massless_off_shell_independent_fields"] = sorted(set(gen))
    res["massless_on_the_free_field_equation"] = sorted({nullity(operator(on_shell(rng, 0), 0), P) for _ in range(20)})
    for m2 in (1, 2, 5):
        off = [nullity(operator([int(v) for v in rng.integers(2, P, size=4)], m2), P) for _ in range(20)]
        on = [nullity(operator(on_shell(rng, m2), m2), P) for _ in range(20)]
        res[f"m^2 = {m2}"] = dict(off_the_free_field_equation=sorted(set(off)), on_it=sorted(set(on)))
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(HERE, "spin2.json"), "w"), indent=1)
