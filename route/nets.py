"""Stage 1, cells: a plane net as vertices, edges and faces, with the interior and boundary sums between them.

A net is periodic in two directions. One unit cell holds a few sites; a bond joins site i in the home cell to
site j in the cell (dx, dy). A wave multiplies a value by the step factor X for each cell stepped along the
first direction and by Y along the second, so every sum over the net becomes a small matrix in X and Y.

    interior sum, vertices -> edges:   (d0 f)(bond) = w X^dx Y^dy f(j) - f(i)
    interior sum, edges -> faces:      (d1 g)(face) = signed sum of g around the face's boundary
    boundary sums:                     the same arrays reversed (transpose, with X -> 1/X, Y -> 1/Y)

The boundary of a boundary is empty: d1 d0 = 0 (checked for every net that has no turns on its bonds).

Sources of nets: a few built here from site positions (bonds join nearest neighbours), and the plane nets of
the Reticular Chemistry Structure Resource (RCSR), expanded from their asymmetric units with the plane groups
and checked against RCSR's own coordination sequences.
"""
import math
import os
from collections import deque

import sympy as sp

X, Y = sp.symbols("X Y")
DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "rcsr")
RCSR_FILES = {"2dall.txt": "http://rcsr.net/data/2dall.txt",
              "RCSRnets-2019-06-01.cgd": "http://rcsr.net/downloads/RCSRnets-2019-06-01.cgd"}


def dag(M):
    """the reversed array: transpose, each step factor inverted, each turn reversed"""
    return M.T.applyfunc(lambda e: sp.conjugate(e).subs({X: 1 / X, Y: 1 / Y}, simultaneous=True)
                         if e != 0 else e).subs({sp.conjugate(X): X, sp.conjugate(Y): Y})


class Net:
    def __init__(self, name, sites, bonds, cell=(1.0, 1.0, 90.0), weights=None, source="built in", info=None):
        self.name = name
        self.sites = [(float(x), float(y)) for x, y in sites]
        self.bonds = [(int(i), int(j), (int(o[0]), int(o[1]))) for i, j, o in bonds]
        self.weights = list(weights) if weights is not None else [1] * len(self.bonds)
        self.cell, self.source, self.info = tuple(cell), source, dict(info or {})

    # ---- geometry
    def cart(self, f):
        a, b, g = self.cell
        g = math.radians(g)
        return (a * f[0] + b * math.cos(g) * f[1], b * math.sin(g) * f[1])

    def half_edges(self):
        """(start site, end site, cell offset of the end, bond index, +1 or -1)"""
        out = []
        for b, (i, j, (dx, dy)) in enumerate(self.bonds):
            out.append((i, j, (dx, dy), b, 1))
            out.append((j, i, (-dx, -dy), b, -1))
        return out

    def degrees(self):
        d = [0] * len(self.sites)
        for i, j, _ in self.bonds:
            d[i] += 1
            d[j] += 1
        return d

    def coordination_sequence(self, site, n=10):
        nb = [[] for _ in self.sites]
        for i, j, o, _, _ in self.half_edges():
            nb[i].append((j, o))
        seen, shell, seq = {(site, 0, 0)}, deque([(site, 0, 0)]), []
        for _ in range(n):
            nxt = deque()
            for s, cx, cy in shell:
                for j, (dx, dy) in nb[s]:
                    k = (j, cx + dx, cy + dy)
                    if k not in seen:
                        seen.add(k)
                        nxt.append(k)
            seq.append(len(nxt))
            shell = nxt
        return seq

    def faces(self):
        """each face as a list of (bond index, sign, cell of the bond's home end), walked around its boundary"""
        H = self.half_edges()
        out_of = [[] for _ in self.sites]
        for h, (i, j, o, b, s) in enumerate(H):
            p, q = self.cart(self.sites[i]), self.cart((self.sites[j][0] + o[0], self.sites[j][1] + o[1]))
            out_of[i].append((math.atan2(q[1] - p[1], q[0] - p[0]), h))
        order = [[h for _, h in sorted(lst)] for lst in out_of]
        nxt = {}
        for h, (i, j, o, b, s) in enumerate(H):
            back = h ^ 1                                   # the same bond walked the other way, leaving j
            ring = order[j]
            nxt[h] = ring[(ring.index(back) - 1) % len(ring)]
        faces, used = [], set()
        for h0 in range(len(H)):
            if h0 in used:
                continue
            face, h, cx, cy = [], h0, 0, 0
            while True:
                used.add(h)
                i, j, o, b, s = H[h]
                home = (cx, cy) if s == 1 else (cx + o[0], cy + o[1])
                face.append((b, s, home))
                cx, cy = cx + o[0], cy + o[1]
                h = nxt[h]
                if h == h0:
                    break
            if (cx, cy) != (0, 0):
                raise ValueError(f"{self.name}: a face does not close; the drawing is not a tiling")
            faces.append(face)
        return faces

    # ---- sums on waves
    def d0(self):
        M = sp.zeros(len(self.bonds), len(self.sites))
        for b, (i, j, (dx, dy)) in enumerate(self.bonds):
            M[b, j] += self.weights[b] * X ** dx * Y ** dy
            M[b, i] -= 1
        return M

    def d1(self):
        F = self.faces()
        M = sp.zeros(len(F), len(self.bonds))
        for f, face in enumerate(F):
            for b, s, (cx, cy) in face:
                M[f, b] += s * X ** cx * Y ** cy
        return M

    def counts(self):
        F = self.faces()
        sizes = sorted(len(f) for f in F)
        return {"vertices": len(self.sites), "edges": len(self.bonds), "faces": len(F),
                "face sizes": sizes, "degrees": sorted(self.degrees())}

    def check(self):
        """Euler's count on the torus, and the boundary of a boundary (only without turns on the bonds)"""
        c = self.counts()
        euler = c["vertices"] - c["edges"] + c["faces"] == 0
        closed = None
        if all(w == 1 for w in self.weights):
            closed = (self.d1() * self.d0()).applyfunc(sp.expand) == sp.zeros(c["faces"], c["vertices"])
        return {"V - E + F = 0": euler, "boundary of a boundary is empty": closed}


def from_nearest(name, sites, cell, **kw):
    """bonds join every pair of sites at the smallest distance"""
    net = Net(name, sites, [], cell)
    cand = []
    for i, p in enumerate(sites):
        for j, q in enumerate(sites):
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if (j, dx, dy) > (i, 0, 0):
                        a, b = net.cart(p), net.cart((q[0] + dx, q[1] + dy))
                        cand.append((math.hypot(a[0] - b[0], a[1] - b[1]), i, j, (dx, dy)))
    dmin = min(c[0] for c in cand)
    bonds = [(i, j, o) for d, i, j, o in cand if d < dmin * (1 + 1e-6)]
    return Net(name, sites, bonds, cell, **kw)


def builtin():
    t = 1.0 / 3
    nets = {
        "square": from_nearest("square", [(0, 0)], (1, 1, 90)),
        "triangular": from_nearest("triangular", [(0, 0)], (1, 1, 120)),
        "honeycomb": from_nearest("honeycomb", [(t, 2 * t), (2 * t, t)], (1, 1, 120)),
        "kagome": from_nearest("kagome", [(0.5, 0), (0, 0.5), (0.5, 0.5)], (1, 1, 120)),
        "lieb": from_nearest("lieb", [(0, 0), (0.5, 0), (0, 0.5)], (1, 1, 90)),
    }
    # square mesh with half a unit of flux through every face: two sites, one bond turned by -1
    nets["square, half flux"] = Net("square, half flux", [(0, 0), (0.5, 0)],
                                    [(0, 1, (0, 0)), (1, 0, (1, 0)), (0, 0, (0, 1)), (1, 1, (0, 1))],
                                    (2, 1, 90), weights=[1, 1, 1, -1])
    return nets


# ---------------------------------------------------------------- RCSR plane nets
def _ops(group):
    """general positions of the plane groups (standard settings), as functions of (x, y)"""
    h = 0.5
    p2 = [lambda x, y: (x, y), lambda x, y: (-x, -y)]
    p4 = p2 + [lambda x, y: (-y, x), lambda x, y: (y, -x)]
    p3 = [lambda x, y: (x, y), lambda x, y: (-y, x - y), lambda x, y: (-x + y, -x)]
    p6 = p3 + [lambda x, y: (-x, -y), lambda x, y: (y, -x + y), lambda x, y: (x - y, x)]
    m3a = [lambda x, y: (-y, -x), lambda x, y: (-x + y, y), lambda x, y: (x, x - y)]
    m3b = [lambda x, y: (y, x), lambda x, y: (x - y, -y), lambda x, y: (-x, -x + y)]
    mm = p2 + [lambda x, y: (-x, y), lambda x, y: (x, -y)]
    centred = lambda ops: ops + [(lambda f: (lambda x, y: (f(x, y)[0] + h, f(x, y)[1] + h)))(f) for f in ops]
    table = {
        "p1": [lambda x, y: (x, y)], "p2": p2,
        "pm": [lambda x, y: (x, y), lambda x, y: (-x, y)],
        "pg": [lambda x, y: (x, y), lambda x, y: (-x, y + h)],
        "cm": centred([lambda x, y: (x, y), lambda x, y: (-x, y)]),
        "p2mm": mm,
        "p2mg": p2 + [lambda x, y: (-x + h, y), lambda x, y: (x + h, -y)],
        "p2gg": p2 + [lambda x, y: (-x + h, y + h), lambda x, y: (x + h, -y + h)],
        "c2mm": centred(mm),
        "p4": p4,
        "p4mm": p4 + [lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (y, x), lambda x, y: (-y, -x)],
        "p4gm": p4 + [lambda x, y: (-x + h, y + h), lambda x, y: (x + h, -y + h),
                      lambda x, y: (y + h, x + h), lambda x, y: (-y + h, -x + h)],
        "p3": p3, "p3m1": p3 + m3a, "p31m": p3 + m3b, "p6": p6, "p6mm": p6 + m3a + m3b,
    }
    return table.get(group)


def fetch_rcsr():
    import urllib.request
    os.makedirs(DATA, exist_ok=True)
    for name, url in RCSR_FILES.items():
        path = os.path.join(DATA, name)
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "curl"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as f:
                f.write(r.read())
    return DATA


def _rcsr_info():
    """symbol -> names, keywords and coordination sequences, from RCSR's list of plane nets"""
    path = os.path.join(DATA, "2dall.txt")
    info = {}
    if not os.path.exists(path):
        return info
    lines = [l.rstrip("\n") for l in open(path, encoding="latin-1")]
    i = 0
    while i < len(lines):
        if lines[i].strip() != "start":
            i += 1
            continue
        try:
            sym = lines[i + 2].strip()
            k = i + 3
            block = {}
            for key in ("other symbols", "names", "other names", "keywords"):
                n = int(lines[k].split("!")[0])
                block[key] = [l.strip() for l in lines[k + 1:k + 1 + n]]
                k += 1 + n
            k += 3                                           # two group names and the cell
            nv = int(lines[k].split()[0])
            k += 1
            seqs = []
            for _ in range(nv):
                seqs.append(([int(v) for v in lines[k + 3].split()[:10]], int(lines[k].split()[1])))
                k += 5
            block["sequences"] = seqs
            info[sym] = block
        except (ValueError, IndexError):
            pass
        i += 1
    return info


def rcsr_nets(max_sites=6):
    """the plane nets of RCSR with at most max_sites vertices in the cell: (nets, list of those skipped and why)"""
    path = os.path.join(DATA, "RCSRnets-2019-06-01.cgd")
    if not os.path.exists(path):
        return {}, [("all", "RCSR files are not downloaded; run python3 -m route fetch")]
    info = _rcsr_info()
    nets, skipped = {}, []
    for block in open(path, encoding="latin-1").read().split("CRYSTAL")[1:]:
        f = {"NODE": [], "EDGE": []}
        for line in block.splitlines():
            w = line.split()
            if not w or w[0].startswith("#"):
                continue
            if w[0] in ("NAME", "GROUP"):
                f[w[0]] = w[1]
            elif w[0] == "CELL":
                f["CELL"] = [float(v) for v in w[1:]]
            elif w[0] in ("NODE", "EDGE"):
                f[w[0]].append(w[1:])
        if len(f.get("CELL", [])) != 3 or "NAME" not in f or "GROUP" not in f:
            continue                                         # a net in space, not in the plane
        name, ops = f["NAME"], _ops(f["GROUP"])
        if ops is None:
            skipped.append((name, f"plane group {f['GROUP']} not in the table"))
            continue
        try:
            net = _expand(name, f, ops)
        except ValueError as e:
            skipped.append((name, str(e)))
            continue
        if len(net.sites) > max_sites:
            skipped.append((name, f"{len(net.sites)} vertices in the cell"))
            continue
        meta = info.get(name, {})
        want = sorted((tuple(s), d) for s, d in meta.get("sequences", []))
        got = sorted({(tuple(net.coordination_sequence(i)), net.degrees()[i]) for i in range(len(net.sites))})
        if want and got != want:
            skipped.append((name, "coordination sequences differ from RCSR's"))
            continue
        try:
            ok = net.check()
        except ValueError as e:
            skipped.append((name, str(e)))
            continue
        if not all(v for v in ok.values() if v is not None):
            skipped.append((name, "cell counts fail"))
            continue
        net.info = {"names": meta.get("names", []), "keywords": meta.get("keywords", []),
                    "other symbols": meta.get("other symbols", []), "plane group": f["GROUP"],
                    "checked against RCSR coordination sequences": bool(want)}
        net.source = "RCSR"
        nets[name] = net
    return nets, skipped


def _expand(name, f, ops, tol=2e-3):
    wrap = lambda v: v - math.floor(v + tol)
    sites = []

    def index(p):
        q = (wrap(p[0]), wrap(p[1]))
        for k, s in enumerate(sites):
            if abs(s[0] - q[0]) < tol and abs(s[1] - q[1]) < tol:
                return k, (round(p[0] - s[0]), round(p[1] - s[1]))
        return None, None

    for node in f["NODE"]:
        x, y = float(node[2]), float(node[3])
        for op in ops:
            p = op(x, y)
            if index(p)[0] is None:
                sites.append((wrap(p[0]), wrap(p[1])))
    bonds = set()
    for e in f["EDGE"]:
        a, b = (float(e[0]), float(e[1])), (float(e[2]), float(e[3]))
        for op in ops:
            i, ci = index(op(*a))
            j, cj = index(op(*b))
            if i is None or j is None:
                raise ValueError("an edge ends where there is no vertex")
            o = (cj[0] - ci[0], cj[1] - ci[1])
            if (j, (-o[0], -o[1])) < (i, o):
                i, j, o = j, i, (-o[0], -o[1])
            if i == j and o == (0, 0):
                raise ValueError("an edge joins a vertex to itself")
            bonds.add((i, j, o))
    net = Net(name, sites, sorted(bonds), (f["CELL"][0], f["CELL"][1], f["CELL"][2]))
    want = {int(node[1]) for node in f["NODE"]}
    if set(net.degrees()) != want:
        raise ValueError(f"degrees {sorted(set(net.degrees()))} differ from RCSR's {sorted(want)}")
    return net
