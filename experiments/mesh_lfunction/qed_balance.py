# QED on the 4D mesh: does the path integral balance against a product over prime closed paths, with s a rotor?
# Note: docs/lfunction/qed_primes.tex.  Each numbered block is one equation of the note.
import numpy as np, itertools, math, collections
from numpy.polynomial.hermite_e import hermegauss
from qed_primes import P, E, loops
import qed_e2

def spin(seq):                                    # corners c and rotor angle phi of a closed path
    T = np.eye(4)
    for d in seq: T = T @ P[d]
    c = sum(seq[i] != seq[(i+1) % len(seq)] for i in range(len(seq)))
    return c, math.acos(max(-1, min(1, np.trace(T).real * 2**(c/2) / 2)))
def current(seq):                                 # edges of the path as (base point, direction, sign)
    x, out = np.zeros(4, int), []
    for d in seq:
        m = abs(d) - 1
        out.append((tuple(x), m, 1) if d > 0 else (tuple(x - np.eye(4, dtype=int)[m]), m, -1)); x = x + E[d]
    return out
def Mww(ja, jb, G):                               # double sum of G over the edges of two paths
    return sum(s*t*G(np.subtract(x, y)) for x, m, s in ja for y, n, t in jb if m == n)

# 1. det(1 - kappa H[A]) = product over prime paths, for a random A (3^4 periodic mesh, primes up to length 6).
L = 3; rng = np.random.default_rng(1); A = rng.normal(0, 0.7, (L, L, L, L, 4))
sites = list(itertools.product(range(L), repeat=4)); num = {x: i for i, x in enumerate(sites)}
def step(x, d): return tuple((np.array(x) + E[d]) % L)
def link(x, d): return A[x + (d-1,)] if d > 0 else -A[step(x, d) + (-d-1,)]
primes = {}
for n in range(3, 7):
    for seq in itertools.product(list(P), repeat=n):
        if any(seq[i] == -seq[(i+1) % n] for i in range(n)) or (sum(E[d] for d in seq) % L).any(): continue
        T = np.eye(4)
        for d in seq: T = T @ P[d]
        for x in sites:
            xs = [x]
            for d in seq[:-1]: xs.append(step(xs[-1], d))
            rots = [(num[xs[i]], seq[i:] + seq[:i]) for i in range(n)]
            if len(set(rots)) < n or min(rots) != rots[0]: continue
            primes[rots[0]] = (n, T, sum(link(y, d) for y, d in zip(xs, seq)), list(zip(xs, seq)))
print(f"1. random A on a {L}^4 mesh, {len(primes)} prime paths up to length 6")
for kap in (0.01, 0.02, 0.04):
    D = np.eye(4*len(sites), dtype=complex)
    for x in sites:
        for d in P:
            i, j = num[x], num[step(x, d)]
            D[4*i:4*i+4, 4*j:4*j+4] -= 2*kap*np.exp(1j*link(x, d))*P[d]
    lhs = np.linalg.slogdet(D)[1]
    rhs = sum(np.log(np.linalg.det(np.eye(4) - (2*kap)**n*np.exp(1j*th)*T)) for n, T, th, _ in primes.values()).real
    print(f"   kappa = {kap}: log det {lhs:.10e}, primes {rhs:.10e}, difference {lhs-rhs:.1e}  (next length 7: kappa^7 = {kap**7:.1e})")

# 2. One prime with its reverse, photon integrated: theta = e oint A is Gaussian with variance e^2 M.
xs_, ws_ = hermegauss(120); ws_ = ws_ / ws_.sum()
def g(phi, X, th): return (1 - 2*np.cos(phi+th)*X + X*X) * (1 - 2*np.cos(phi-th)*X + X*X)
def F(phi, X, e2M):
    q, c = math.exp(-e2M/2), math.cos(phi)
    root = complex((1-q*q) * (2 + 2*q*q - 4*c*c)) ** .5
    return ((1 - (2*q*c + root)*X + X*X) * (1 - (2*q*c - root)*X + X*X)).real
print("2. one prime: photon average of its factor, against two Euler factors")
for phi in (math.pi, 2*math.pi/3, math.pi/4):
    X = 0.2; row = []
    for e2M in (0.4, 0.1, 0.025):
        avg = (ws_ * g(phi, X, math.sqrt(e2M)*xs_)).sum()
        row.append((avg - F(phi, X, e2M), avg - g(phi, X, math.sqrt(e2M))))
    print(f"   phi = {math.degrees(phi):5.1f}: exact form, error {max(abs(r[0]) for r in row):.0e};"
          f"  angles phi +- e sqrt(M), error at e^2 M = 0.4, 0.1, 0.025: " + ", ".join(f"{r[1]:.2e}" for r in row))

# 3. Two different primes, each with its reverse: what is left over after their own factors.
def left_over(pa, pb, X, e2, Ma, Mb, Mab):
    cov = e2*np.array([[Ma, Mab], [Mab, Mb]]); Lc = np.linalg.cholesky(cov); tot = 0
    for u, wu in zip(xs_, ws_):
        ta, tb = Lc[0, 0]*u, Lc[1, 0]*u + Lc[1, 1]*xs_
        tot += wu * (ws_ * g(pa, X, ta) * g(pb, X, tb)).sum()
    return math.log(tot) - math.log(F(pa, X, e2*Ma)) - math.log(F(pb, X, e2*Mb))
print("3. two primes: log of the average minus the two one-prime factors, against 8 e^4 M(w,w')^2 cos cos X X'")
pa, pb, Ma, Mb, Mab = math.pi, math.pi/3, .5, .8, .13
for X, e2 in ((1e-2, .3), (1e-3, .3), (1e-3, .1), (1e-3, .03)):
    lo = left_over(pa, pb, X, e2, Ma, Mb, Mab)
    full = 16*X*X*math.cos(pa)*math.cos(pb)*math.exp(-e2*(Ma+Mb)/2)*(math.cosh(e2*Mab)-1)
    print(f"   X = {X}, e^2 = {e2}: left over {lo:.5e}, all orders in e {full:.5e}, leading {8*e2*e2*Mab**2*math.cos(pa)*math.cos(pb)*X*X:.5e}")

# 4. The shortest primes: n, c, phi, M(w,w) on a large mesh (64^4), and s.
Lb = 64; k2 = sum(np.meshgrid(*[4*np.sin(np.pi*np.arange(Lb)/Lb)**2]*4, indexing='ij')); k2[0, 0, 0, 0] = 1
Gb = 1/k2; Gb[0, 0, 0, 0] = 0; Gb = np.fft.ifftn(Gb).real
Gbig = lambda r: Gb[tuple(np.array(r) % Lb)]
print("4. shortest primes (per vertex, both directions counted): length, corners, angle, M(w,w), how many")
allp = {}
for n in (4, 6, 8):
    cl = collections.Counter()
    for seq in loops(n):
        c, phi = spin(seq); j = current(seq); allp[seq] = (n, c, phi, j)
        cl[(n, c, round(math.degrees(phi), 1), round(Mww(j, j, Gbig), 4))] += 1
    for key in sorted(cl): print("   ", key, cl[key])

# 5. The e^2 term of log Z per vertex on the 5^4 mesh: path integral (second-order expansion) against the primes up to length 6.
G5 = lambda r: qed_e2.G[qed_e2.idx[tuple(np.array(r) % 5)]]
line = [((i, 0, 0, 0), 0, 1) for i in range(5)]
terms = collections.defaultdict(float); terms[5] = (8/5) * 32 * Mww(line, line, G5)       # straight paths round the mesh
for seq, (n, c, phi, j) in allp.items():
    if n <= 6: terms[n] += math.cos(phi) * 2**(n - c/2) * Mww(j, j, G5)
print("5. e^2 term per vertex, 5^4 mesh: primes give " + " ".join(f"{terms[n]:+.4f} kappa^{n}" for n in sorted(terms)))
for kap in (0.00125, 0.0025, 0.005, 0.01):
    c = qed_e2.C(kap); pr = sum(terms[n]*kap**n for n in terms)
    print(f"   kappa = {kap}: path integral {c:.6e}, primes {pr:.6e}, ratio {c/pr:.5f}")

# 6. Infinite mesh, per vertex: log Z / Z_photon = W0 + e^2 W1 + ..., first order in each prime, lengths 4 and 6.
W0, W1 = collections.defaultdict(float), collections.defaultdict(float)
for seq, (n, c, phi, j) in allp.items():
    if n <= 6:
        W0[n] += -2*math.cos(phi) * 2**(n - c/2); W1[n] += math.cos(phi) * 2**(n - c/2) * Mww(j, j, Gbig)
print("6. infinite mesh: W0 = " + " ".join(f"{W0[n]:+.1f} kappa^{n}" for n in sorted(W0)) + ";  W1 = " + " ".join(f"{W1[n]:+.2f} kappa^{n}" for n in sorted(W1)))
for name, seq in (("square", (1, 2, -1, -2)), ("1 x 2 rectangle", (1, 1, 2, -1, -1, -2)),
                  ("two squares folded along an edge", (1, 2, -1, 3, -2, -3)), ("skew hexagon", (1, 2, 3, -1, -2, -3))):
    c, phi = spin(seq); j = current(seq); M = Mww(j, j, Gbig)
    print(f"   {name}: n = {len(seq)}, c = {c}, phi = {math.degrees(phi):.0f}, M = {M:.4f}, sqrt M = {math.sqrt(M):.4f}")

# 7. The corner rule in geometric algebra, for any angles. A wave moving along the unit vector a is kept by (1+a)/2.
#    At a corner a -> b with turning angle alpha: (1+b)/2 (1+a)/2 = cos(alpha/2) R (1+a)/2, R the rotor turning a into b.
from qed_primes import g as gam
vec = lambda a: sum(a[m]*gam[m] for m in range(4)); proj = lambda a: (np.eye(4) + vec(a))/2
rng = np.random.default_rng(3); worst = 0
for _ in range(200):
    a, b = rng.normal(size=4), rng.normal(size=4); a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    ch = math.sqrt((1 + a @ b)/2); R = (np.eye(4) + vec(b) @ vec(a)) / (2*ch)
    worst = max(worst, abs(proj(b) @ proj(a) - ch * R @ proj(a)).max(), abs(R @ R.conj().T - np.eye(4)).max())
print(f"7. corner rule, 200 random pairs of directions: largest error {worst:.0e}")
def round_trip(dirs):                             # scale and rotor angle for a closed path with these directions in turn
    dirs = [np.array(d, float)/np.linalg.norm(d) for d in dirs]; T = np.eye(4)
    for d in dirs: T = proj(d) @ T
    scale = math.prod(math.sqrt((1 + dirs[i] @ dirs[(i+1) % len(dirs)])/2) for i in range(len(dirs)))
    ev = np.linalg.eigvals(T); ev = ev[np.argsort(-abs(ev))][:2]
    return scale, abs(ev), math.degrees(abs(np.angle(ev[0])))
for name, dirs in (("square", [(1,0,0,0), (0,1,0,0), (-1,0,0,0), (0,-1,0,0)]),
                   ("regular hexagon in a plane", [(math.cos(k*math.pi/3), math.sin(k*math.pi/3), 0, 0) for k in range(6)]),
                   ("skew four-sided path, tetrahedral directions", [(1,1,1,0), (1,-1,-1,0), (-1,1,-1,0), (-1,-1,1,0)]),
                   ("skew hexagon", [(1,0,0,0), (0,1,0,0), (0,0,1,0), (-1,0,0,0), (0,-1,0,0), (0,0,-1,0)]),
                   ("eight steps in four directions", [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1), (-1,0,0,0), (0,-1,0,0), (0,0,-1,0), (0,0,0,-1)])):
    sc, ev, phi = round_trip(dirs)
    print(f"   {name}: product of cos(alpha/2) = {sc:.6f}, sizes of the two eigenvalues = {ev[0]:.6f}, {ev[1]:.6f}, rotor angle = {phi:.2f}")
for _ in range(3):
    dirs = rng.normal(size=(7, 4)); sc, ev, phi = round_trip(dirs)
    print(f"   random seven-sided path: product of cos(alpha/2) = {sc:.6f}, sizes = {ev[0]:.6f}, {ev[1]:.6f}, rotor angle = {phi:.2f}")

# 8. Where to put the photon in s. Going r times round, the photon average multiplies the term by exp(-r^2 e^2 M / 2).
e2M = 0.02
print("8. one photon, r times round: path integral, phase angle e sqrt(M) in s, number part of s shifted by e^2 M / 2 (e^2 M = 0.02)")
for r in (1, 2, 3):
    print(f"   r = {r}: {math.exp(-r*r*e2M/2) - 1:+.6f}  {math.cos(r*math.sqrt(e2M)) - 1:+.6f}  {math.exp(-r*e2M/2) - 1:+.6f}")

# 9. All orders in e at once. On the 3^4 mesh the photon field is sampled from its Gaussian weight and the electron's
#    determinant averaged; against the primes, each with the factor exp(-e^2 M(w,w)/2) (first order in each prime).
kk = 2*np.pi*np.arange(L)/L; k2s = sum(np.meshgrid(*[4*np.sin(kk/2)**2]*4, indexing='ij')); k2s[0, 0, 0, 0] = 1
Gk3 = 1/k2s; Gk3[0, 0, 0, 0] = 0; G3 = np.fft.ifftn(Gk3).real
def M3(links):
    j = [(x, d-1, 1) if d > 0 else (step(x, d), -d-1, -1) for x, d in links]
    return sum(s1*s2*G3[tuple(np.subtract(x, y) % L)] for x, m1, s1 in j for y, m2, s2 in j if m1 == m2)
kap = 0.02; pw = [(-np.trace(T).real * (2*kap)**n, M3(links)) for n, T, th, links in primes.values()]
pairs = [(num[x], num[step(x, d)], d, x) for x in sites for d in P]
def logdet(Af):
    D = np.eye(4*len(sites), dtype=complex)
    for i, j, d, x in pairs:
        ph = Af[x + (d-1,)] if d > 0 else -Af[step(x, d) + (-d-1,)]
        D[4*i:4*i+4, 4*j:4*j+4] -= 2*kap*np.exp(1j*ph)*P[d]
    sg, ld = np.linalg.slogdet(D); return np.log(sg) + ld
ld0 = logdet(np.zeros((L, L, L, L, 4))).real; es = (1.0, 2.0, 3.0); acc = {e: [] for e in es}
for _ in range(1500):
    A0 = np.stack([np.fft.ifftn(np.sqrt(Gk3) * np.fft.fftn(rng.normal(size=(L,)*4))).real for m in range(4)], axis=-1)
    for e in es: acc[e].append(np.exp(logdet(e*A0) - ld0))
print(f"9. photon field sampled 1500 times on the {L}^4 mesh, kappa = {kap}: log of the averaged determinant, relative to e = 0")
for e in es:
    v = np.array(acc[e]); mean = v.mean().real; err = v.real.std() / math.sqrt(len(v))
    pred = sum(wt * (math.exp(-e*e*M/2) - 1) for wt, M in pw)
    print(f"   e = {e}: sampled {math.log(mean):+.5e} +- {err/mean:.1e}, primes with Gaussian factors {pred:+.5e}")
