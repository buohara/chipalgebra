"""A field with spin on the curved mesh: the frame is carried from face to face by a rotor.

A field of spin weight s on the faces of {N,3} has one complex number per face, its component in a frame fixed in
the face. Across an edge the two faces unfold flat, and the rotor that carries the frame of one face to the frame
of the other is the gauge field of gravity: round a vertex the frames turn by the missing angle pi (6/N - 1), so
the field sees the flux s x (missing angle) at every vertex. s = 0 is the scalar on faces, s = 1 a tangent vector,
s = 2 the part of the metric with both indices along the curved mesh.

On darts (the group elements g; dart g T^k is the k-th side of the face of g, turned by k x 2 pi / N):
    phi(g T) = zeta^(-s) phi(g),   zeta = exp(2 pi i / N)
    (H phi)(g) = (-1)^s  sum over k of  zeta^(s k) phi(g T^k x)        (the neighbours, carried into the frame of g)
and the shells are the eigenvalues mu of N - H. The equation on (mesh) x (square net) is u3 + u4 = c + mu.
The curvature terms that a full spin-2 operator adds to c in each sector are not included.

Checks: H is Hermitian; s = 0 gives the face operator of meshes.py; on the flat mesh N = 6 every s gives the
spectrum of s = 0; where s x (missing angle) is a whole turn (N = 3, s = 2; N = 4, s = 4) the same holds.

Run time: 20 s.   python3 spin.py
"""
import cmath, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(10 ** 9)
import meshes                        # noqa: E402


def hop(m, s):
    N, mul, x = m["N"], m["mul"], m["x"]
    zeta = cmath.exp(2j * cmath.pi / N)
    pos = {g: (f, k) for f, orb in enumerate(m["faces"]) for k, g in enumerate(orb)}
    H = np.zeros((m["nF"], m["nF"]), dtype=complex)
    for f, orb in enumerate(m["faces"]):
        for k, g in enumerate(orb):                            # g = g_f T^k
            f2, k2 = pos[mul(g, x)]
            H[f, f2] += (-1) ** s * zeta ** (s * k) * zeta ** (-s * k2)
    return H


def shells(m, s):
    """[(eigenvalue of N - H, multiplicity)] and the largest departure of H from a Hermitian matrix"""
    H = hop(m, s)
    herm = float(np.abs(H - H.conj().T).max())
    w = np.linalg.eigvalsh(m["N"] * np.eye(m["nF"]) - (H + H.conj().T) / 2)
    out, i = [], 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < 1e-8:
            j += 1
        out.append((float(w[i]), j - i))
        i = j
    return out, herm


def equation(value, pool=None):
    """the equation of least degree with small whole coefficients that the value satisfies (recognised from 12
    digits): (equation, degree), or None. The other roots can lie in the sector of another spin."""
    for d in range(1, 7):
        pol = pari(f"algdep({value!r}, {d})")
        if int(pari.poldegree(pol)) != d or not int(pari.polisirreducible(pol)):
            continue
        roots = [complex(r) for r in pari.polroots(pol)]
        if abs(complex(pari(f"subst({pol}, x, {value!r})"))) < 1e-8 and int(pari(f"vecmax(abs(Vec({pol})))")) < 400 \
                and all(abs(r.imag) < 1e-9 for r in roots):
            return str(pol), d
    return None


if __name__ == "__main__":
    res = {}
    for N in (3, 4, 5, 6, 7):
        m = meshes.mesh(N)
        base, _ = shells(m, 0)
        _, _, L2 = meshes.laplacians(m)
        w2 = np.linalg.eigvalsh(L2.astype(float))
        check0 = bool(np.allclose(sorted(v for v, k in base for _ in range(k)), w2, atol=1e-8))
        res[N] = {"s=0 equals the face operator": check0}
        for s in (1, 2, 3):
            sh, herm = shells(m, s)
            pool = [v for v, _ in sh]
            eqs = {}
            for v, k in sh:
                e = equation(v, pool)
                key = e[0] if e else f"not recognised ({v:.9f})"
                eqs.setdefault(key, [0, e[1] if e else None])
                eqs[key][0] = k
            same = len(sh) == len(base) and all(abs(a[0] - b[0]) < 1e-8 and a[1] == b[1] for a, b in zip(sh, base))
            res[N][f"s={s}"] = dict(hermitian_defect=herm, equal_to_scalar=bool(same),
                                    shells=[dict(equation=k, multiplicity=v[0], degree=v[1]) for k, v in eqs.items()],
                                    values=[(round(v, 9), k) for v, k in sh])
            print(f"N = {N}, s = {s}: Hermitian to {herm:.1e}; same spectrum as the scalar: {same}")
            print("    shells (equation of mu : multiplicity):", {k: v[0] for k, v in eqs.items()})
    json.dump(res, open(os.path.join(HERE, "spin.json"), "w"), indent=1)
