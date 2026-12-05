"""Sum over a fluctuating gauge field, exactly, on a small mesh.
4 x 4 periodic square mesh. The gauge field is a sign on every edge (the simplest gauge group); a cell is
'frustrated' when the product of signs around it is -1 (half a flux quantum). For each of the 2^17 gauge-
inequivalent sign patterns s, the matter field contributes det(M - A_s), a polynomial in M whose roots are the
frequencies in that background. Summed with weight w^(number of frustrated cells):
     Z(M, w) = sum_s  w^f(s) det(M - A_s).
w = 0: only zero-flux backgrounds (the free theory).  w = 1: all backgrounds equally (strongest coupling).
The roots of Z in M are the interacting theory's counterpart of the frequency equation."""
import numpy as np, itertools, math
N = 4; n = N * N
vid = lambda i, j: (i % N) * N + (j % N)
hor = [(i, j) for i in range(N) for j in range(N)]           # edge (i,j)-(i,j+1)
ver = [(i, j) for i in range(N) for j in range(N)]           # edge (i,j)-(i+1,j)
tree = set([("v", i, j) for i in range(N - 1) for j in range(N)] + [("h", 0, j) for j in range(N - 1)])
free = [("h", i, j) for (i, j) in hor if ("h", i, j) not in tree] + [("v", i, j) for (i, j) in ver if ("v", i, j) not in tree]
assert len(free) == 17
allE = [("h", i, j) for (i, j) in hor] + [("v", i, j) for (i, j) in ver]
eidx = {e: k for k, e in enumerate(allE)}
ends = {("h", i, j): (vid(i, j), vid(i, j + 1)) for (i, j) in hor}; ends.update({("v", i, j): (vid(i, j), vid(i + 1, j)) for (i, j) in ver})

coef = np.zeros((n + 1, n + 1), dtype=object)                 # coef[f][k] = sum of coefficient of M^(n-k) over patterns with f frustrated cells
count = np.zeros(n + 1, dtype=np.int64)
chunk = 1 << 13
for start in range(0, 1 << 17, chunk):
    bits = np.arange(start, start + chunk)
    S = np.ones((chunk, len(allE)), dtype=np.int8)
    for b, e in enumerate(free): S[:, eidx[e]] = 1 - 2 * ((bits >> b) & 1)
    A = np.zeros((chunk, n, n))
    for e, k in eidx.items():
        u, v = ends[e]; A[:, u, v] += S[:, k]; A[:, v, u] += S[:, k]
    fl = np.zeros(chunk, dtype=np.int64)
    for i in range(N):
        for j in range(N):
            pr = S[:, eidx[("h", i, j)]] * S[:, eidx[("v", i, (j + 1) % N)]] * S[:, eidx[("h", (i + 1) % N, j)]] * S[:, eidx[("v", i, j)]]
            fl += (pr < 0)
    lam = np.linalg.eigvalsh(A)
    ps = [np.sum(lam ** k, axis=1) for k in range(n + 1)]
    e = [np.ones(chunk)]
    for k in range(1, n + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * ps[i] for i in range(1, k + 1)) / k)
    C = np.rint(np.array([(-1) ** k * e[k] for k in range(n + 1)]).T).astype(np.int64)     # det(M - A) coefficients, exact integers
    for f in range(n + 1):
        m = fl == f
        if m.any(): coef[f] += C[m].sum(axis=0); count[f] += m.sum()
print("gauge-inequivalent backgrounds by number of frustrated cells:", {f: int(c) for f, c in enumerate(count) if c})

# matching polynomial of the mesh: sum over ways of pairing up neighbouring sites, (-1)^pairs M^(unpaired)
nbr = [[vid(i, j + 1), vid(i, j - 1), vid(i + 1, j), vid(i - 1, j)] for i in range(N) for j in range(N)]
memo = {}
def match(mask):
    if mask == 0: return [1]
    if mask in memo: return memo[mask]
    v = (mask & -mask).bit_length() - 1
    rest = mask & ~(1 << v)
    out = list(match(rest))
    for u in nbr[v]:
        if rest >> u & 1:
            sub = match(rest & ~(1 << u))
            out += [0] * (len(sub) + 1 - len(out))
            for k, c in enumerate(sub): out[k + 1] += c
    memo[mask] = out
    return out
mk = match((1 << n) - 1)
mu = [0] * (n + 1)
for k, c in enumerate(mk): mu[2 * k] = (-1) ** k * c
total = sum(coef[f] for f in range(n + 1))
print("w = 1: sum over all backgrounds / 2^17 equals the pairing polynomial of the mesh:", all(int(t) == (1 << 17) * m for t, m in zip(total, mu)))
print("       pairing counts (0, 1, 2, ... pairs):", mk)

def roots(w):
    c = np.array([float(sum(coef[f][k] * w ** f for f in range(n + 1))) for k in range(n + 1)])
    return np.roots(c / c[0])
print("\n   w     largest |root|   largest imaginary part   (free band edge 4;  tree value 2*sqrt(3) = %.4f)" % (2 * math.sqrt(3)))
for w in (0.0, 0.05, 0.2, 0.5, 0.8, 1.0):
    r = roots(w)
    print("  %.2f      %.4f           %.1e" % (w, np.abs(r).max(), np.abs(r.imag).max()))
r1 = np.sort(roots(1.0).real)
print("\nroots at w = 1:", np.round(r1, 4))
print("each root M solves T^2 - M T + 3 = 0 with |T| = sqrt(3) exactly when |M| <= 2 sqrt(3): all roots satisfy this:", bool(np.all(np.abs(r1) <= 2 * math.sqrt(3))))
