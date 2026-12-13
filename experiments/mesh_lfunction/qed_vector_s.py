# Where can the STA vectors of the QED terms sit in an Euler product? Four placements, each expanded and checked.
# Log of outcomes: TRIED.md, section "QED against an Euler product".
#   A. p^-s = (k - eA)/m, one factor.
#   B. one constant multivector s = sigma + v, ordinary primes.
#   C. s = 1 + D/mu with D the electron's operator (it holds k and A).
#   D. the vector in the label: momentum on a periodic box is a whole-number vector n.
# Runs in about a minute.
import numpy as np, itertools, math
from mpmath import mp, mpf, mpc, zeta, quad, exp, log, pi, sqrt, euler, stieltjes, inf
from scipy.linalg import expm
mp.dps = 20
rng = np.random.default_rng(7)

# ---- 4D mesh algebra (every unit vector squares to +1) and a small periodic mesh with a random photon field
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2); I4 = np.eye(4)
g = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])]
L = 3; V = L ** 4; sites = list(itertools.product(range(L), repeat=4)); idx = {x: i for i, x in enumerate(sites)}

def shift(mu):
    T = np.zeros((V, V))
    for x in sites:
        y = list(x); y[mu] = (y[mu] + 1) % L; T[idx[tuple(y)], idx[x]] = 1
    return T
K = [-0.5j * (shift(mu) - shift(mu).T) for mu in range(4)]              # momentum: the centred difference, times -i
A = [np.diag(rng.normal(0, 0.3, V)) for mu in range(4)]                 # photon field, one number per site and direction
kv = sum(np.kron(K[mu], g[mu]) for mu in range(4))                      # the vector k
Av = sum(np.kron(A[mu], g[mu]) for mu in range(4))                      # the vector A
N = 4 * V; One = np.eye(N)
basis = {(): I4}
for r in range(1, 5):
    for c in itertools.combinations(range(4), r):
        M = I4
        for i in c: M = M @ g[i]
        basis[c] = M

def grades(X):                                                          # size of each grade of an operator on the mesh
    out = np.zeros(5)
    X4 = X.reshape(V, 4, V, 4)
    for c, B in basis.items():
        coef = np.einsum('iajb,ba->ij', X4, np.linalg.inv(B)) / 4
        out[len(c)] += np.linalg.norm(coef) ** 2
    return np.sqrt(out)

if __name__ == "__main__":
    print("A. p^-s = (k - eA)/m, one factor")
    m = 6.0; S = np.linalg.inv(One - kv / m); b = Av / m
    for e in (0.2, 0.1, 0.05):
        x = (kv - e * Av) / m
        exact = np.linalg.inv(One - x)
        ser = S - e * S @ b @ S + e * e * S @ b @ S @ b @ S
        print(f"   e = {e}: 1/(1 - p^-s) against line with 0, 1, 2 photons attached, largest difference {abs(exact - ser).max():.2e}")
    e = 0.3; x = (kv - e * Av) / m; x2 = x @ x
    print("   grades 0..4 of p^-s  :", np.round(grades(x), 6))
    print("   grades 0..4 of p^-2s :", np.round(grades(x2), 6))
    F = sum(np.kron(K[a] @ A[c] - A[c] @ K[a] - K[c] @ A[a] + A[a] @ K[c], g[a] @ g[c]) for a in range(4) for c in range(a + 1, 4))
    sc = sum(np.kron((K[a] - e * A[a]) @ (K[a] - e * A[a]), I4) for a in range(4))
    print(f"   p^-2s minus [number part - e * (differences of A, a plane part)]/m^2: {abs(x2 - (sc - e * F) / m**2).max():.2e}")
    tr = [np.trace(np.linalg.matrix_power(x, n)).real for n in range(1, 13)]
    print("   traces of odd powers:", " ".join(f"{t:.1e}" for t in tr[0::2][:3]))
    ld = np.linalg.slogdet(One - x)[1]
    print(f"   log det(1 - p^-s) = {ld:.10f}; minus the sum of traces of even powers / n, up to n = 12: {-sum(tr[n-1]/n for n in range(2, 13, 2)):.10f}")

    # solved for s, with k and A as plain vectors of spacetime algebra (g0^2 = +1, gi^2 = -1): v = (k - eA)/m, v^2 = rho^2 > 0
    Gs = [g[3]] + [1j * g[i] for i in range(3)]
    kc, Ac, p = np.array([1.3, 0.4, 0, 0]), np.array([0.2, -0.5, 0, 0]), 3.0
    v = sum(((kc - 0.3 * Ac) / 1.1)[i] * Gs[i] for i in range(4)); rho = math.sqrt((v @ v)[0, 0].real); vh = v / rho; B = Gs[2] @ Gs[3]
    for odd in (1, 3):
        sol = -(math.log(rho) * I4 + odd * (math.pi / 2) * B @ (I4 - vh)) / math.log(p)
        print(f"   s = -[ln rho + ({odd} pi/2) B (1 - v^)]/ln p: p^-s minus (k - eA)/m, largest difference {abs(expm(-sol * math.log(p)) - v).max():.1e}")
    print("B. one constant s = sigma + v, ordinary primes")
    G = [g[3]] + [1j * g[i] for i in range(3)]                          # spacetime algebra: G0^2 = +1, Gi^2 = -1
    for name, v in (("timelike v", 0.7 * G[0] + 0.3 * G[1]), ("spacelike v", 0.2 * G[0] + 0.6 * G[2])):
        v2 = (v @ v)[0, 0].real; sig = 3.0; lv = math.sqrt(abs(v2))
        vh = v / lv; err = 0
        for n in (2, 3, 5, 6, 12):
            direct = expm(-(sig * I4 + v) * math.log(n))
            if v2 > 0: form = n ** -(sig + lv) * (I4 + vh) / 2 + n ** -(sig - lv) * (I4 - vh) / 2
            else: form = n ** -sig * (math.cos(lv * math.log(n)) * I4 - math.sin(lv * math.log(n)) * vh)
            err = max(err, abs(direct - form).max())
        com = abs(expm(-(sig * I4 + v) * math.log(2)) @ expm(-(sig * I4 + v) * math.log(3)) - expm(-(sig * I4 + v) * math.log(6))).max()
        print(f"   {name}: v^2 = {v2:+.2f}; n^-s against the two-piece form, largest difference {err:.1e}; 2^-s 3^-s - 6^-s = {com:.1e}")
    k = 0.9 * G[0] + 0.2 * G[3]; lk = math.sqrt((k @ k)[0, 0].real); kh = k / lk; m = 2.0
    print(f"   electron line 1/(m - k) against (1 + k^)/2 /(m - |k|) + (1 - k^)/2 /(m + |k|): "
          f"{abs(np.linalg.inv(m * I4 - k) - ((I4 + kh) / 2 / (m - lk) + (I4 - kh) / 2 / (m + lk))).max():.1e}")
    u = math.cosh(0.5) * G[0] + math.sinh(0.5) * G[1]                   # a second unit vector, u^2 = +1
    a, c = expm(-0.4 * G[0]), expm(-0.4 * u); plane = np.trace(a @ c @ np.linalg.inv(G[0] @ G[1])).real / 4
    print(f"   two factors with different directions, exp(-0.4 g0) exp(-0.4 u): |ab - ba| = {abs(a @ c - c @ a).max():.3f}; plane part of ab = {plane:+.4f} g0g1")

    print("C. s = 1 + D/mu, D = m + i(k - eA): the electron's operator on the mesh")
    lam, U = np.linalg.eigh(kv - 0.3 * Av); m = 1.0
    for mu_ in (10.0, 100.0, 1000.0):
        z = (m + 1j * lam) / mu_
        zs = np.array([complex(zeta(1 + mpc(w))) for w in z])
        d0 = abs(zs - 1 / z).max(); d1 = abs(zs - 1 / z - float(euler)).max(); d2 = abs(zs - 1 / z - float(euler) + float(stieltjes(1)) * z).max()
        print(f"   mu = {mu_:6.0f}: sum of n^-s minus mu/D: {d0:.4f}; minus 0.5772 as well: {d1:.1e}; next term as well: {d2:.1e}   (size of mu/D: {abs(1/z).max():.0f})")
    mu_ = 1.0; z = (m + 1j * lam) / mu_                                   # here s = 2 + i(k - eA): the product converges fast
    primes = [p for p in range(2, 200000) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    lp = np.log(np.array(primes, float)); prod = np.ones(len(z), complex)
    for i in range(0, len(lp), 2000):
        prod *= np.prod(1 / (1 - np.exp(-np.outer(1 + z, lp[i:i + 2000]))), axis=1)
    zs = np.array([complex(zeta(1 + mpc(w))) for w in z])
    print(f"   product over the {len(primes)} primes below 200000 against the sum over n, on every eigenvalue of D: {abs(prod / zs - 1).max():.1e}")
    step = U @ np.diag(np.exp(-(1 + z) * math.log(3))) @ U.conj().T
    print(f"   3^-s is one step of size ln 3: against (1/3) exp(-ln 3 * D/mu), difference {abs(step - expm(-math.log(3) * (One * (1 + m) + 1j * (kv - 0.3 * Av)))).max():.1e}")
    print("   grades 0..4 of 3^-s:", np.round(grades(step), 4))
    # first order in the charge: d/de of (1/mu) sum n^-s at e = 0 against the line with one photon attached
    mu_ = 1000.0; h = 1e-3
    def zmat(e):
        lam_, U_ = np.linalg.eigh(kv - e * Av); w = (m + 1j * lam_) / mu_
        return U_ @ np.diag([complex(zeta(1 + mpc(t))) / mu_ for t in w]) @ U_.conj().T
    S0 = np.linalg.inv(m * One + 1j * kv); d = (zmat(h) - zmat(-h)) / (2 * h)
    print(f"   mu = 1000: d/de of (1/mu) sum n^-s against i S A S: largest difference {abs(d - 1j * S0 @ Av @ S0).max():.1e} (size {abs(S0 @ Av @ S0).max():.2f})")

    print("D. the vector in the label: whole-number momentum vectors n")
    print("   a photon line does this to what sits between its ends (sum over mu of g_mu X g_mu), by grade:",
          [int(round((sum(gm @ basis[c] @ gm for gm in g) @ np.linalg.inv(basis[c]))[0, 0].real)) for c in ((), (0,), (0, 1), (0, 1, 2), (0, 1, 2, 3))])
    kk, pp = rng.integers(-5, 6, 4) + 0.5, rng.integers(-5, 6, 4) + 0.5; q = pp - kk
    ks, ps = sum(kk[i] * g[i] for i in range(4)), sum(pp[i] * g[i] for i in range(4))
    lhs = np.trace(sum(gm @ np.linalg.inv(ks) @ gm for gm in g) @ np.linalg.inv(ps)).real / 4 / (q @ q)
    rhs = -(1 / ((pp @ pp) * (q @ q)) + 1 / ((kk @ kk) * (q @ q)) - 1 / ((kk @ kk) * (pp @ pp)))
    print(f"   one term of the e^2 sum: number part of (photon acting on k^-1) p^-1 (p-k)^-2 = {lhs:+.8f}; from three squares alone: {rhs:+.8f}")
    bq = quad(lambda t: t / (exp(t) - 1), [0, inf]) / (2 * pi ** 2); fq = -quad(lambda t: t / (exp(t) + 1), [0, inf]) / (2 * pi ** 2)
    print(f"   hot gas, single sums: photon b = {bq} (= -zeta(-1) = {-zeta(-1)}); electron f = {fq} (= -(1/2 - 1) zeta(-1) = {(mpf(1)/2) * zeta(-1)})")
    print(f"   e^2 term 2(2bf - f^2) = {2 * (2 * bq * fq - fq ** 2)};  literature -5/288 = {mpf(-5) / 288}")
    mD2 = (2 / pi ** 2) * quad(lambda t: t * t * exp(t) / (exp(t) + 1) ** 2, [0, inf])
    ring = lambda mm: -quad(lambda t: t * t * (mp.log1p(mm * mm / (t * t)) - mm * mm / (t * t)), [0, 1, 100, inf]) / (4 * pi ** 2)
    print(f"   e^3 term from the n = 0 photon term alone, with screening mass^2 = {mD2} e^2: {ring(sqrt(mD2))};  literature 1/(36 sqrt3 pi) = {1 / (36 * sqrt(3) * pi)}")
    R = 12; cnt = {}; cnt_h = {}
    for n in itertools.product(range(-R, R + 1), repeat=4):
        n2 = sum(t * t for t in n); cnt[n2] = cnt.get(n2, 0) + 1
    for n in itertools.product(range(-R, R), repeat=4):
        n2 = sum((2 * t + 1) ** 2 for t in n) // 4; cnt_h[n2] = cnt_h.get(n2, 0) + 1
    sig = lambda n: sum(d for d in range(1, n + 1) if n % d == 0)
    ok = all(cnt[n] == 8 * sig(n) - (32 * sig(n // 4) if n % 4 == 0 else 0) for n in range(1, R * R + 1))
    okh = all(cnt_h.get(n, 0) == (16 * sig(n) if n % 2 else 0) for n in range(1, R * R + 1))
    print(f"   whole-number vectors with n^2 = N, N up to {R*R}: equal to the coefficients of 8(1 - 4^(1-s)) zeta(s) zeta(s-1): {ok}; half-odd vectors, 16(1 - 2^-s)(1 - 2^(1-s)) zeta(s) zeta(s-1): {okh}")
    print("   vector square roots of the primes 2, 3, 5, 7:", [cnt[p] for p in (2, 3, 5, 7)], "= 8(p + 1) for odd p")
    p = 5; s = 2.0; Sm = (s - 0.5) * I4 + 0.5 * g[3]
    print(f"   factor at p = 5: det(1 - p^-S) with S = s - 1/2 + (1/2)(unit vector): {np.linalg.det(I4 - expm(-Sm * math.log(p))).real:.8f}; [(1 - p^-s)(1 - p^(1-s))]^2 = {((1 - p**-s) * (1 - p**(1-s)))**2:.8f}")

    print("E. reference value for the one-photon term: D1/V = 4 m^2 I + 2(d-2) A B - (d-2) A^2")
    # A: one electron wave, B: one photon (zero in continuous space with no temperature), I: the double integral of
    # 1/((k^2+m^2)(q^2+m^2)(k-q)^2). In continuous space I = -(d-2)/(2(d-3)) A^2/m^2, so D1/V = -(d-1)(d-2)/(d-3) A^2.
    from mpmath import gamma
    d = mpf(5) / 2; A1 = gamma(1 - d / 2) / (4 * pi) ** (d / 2)                # m = 1
    inner = lambda k: gamma(2 - d / 2) / (4 * pi) ** (d / 2) * quad(lambda x: (x + x * (1 - x) * k * k) ** (d / 2 - 2), [0, 0.5, 1])
    Idir = 2 * pi ** (d / 2) / gamma(d / 2) / (2 * pi) ** d * quad(lambda k: k ** (d - 1) * inner(k) / (k * k + 1), [0, 1, 10, 100, inf])
    print(f"   d = 2.5: I by direct integration = {mp.nstr(Idir, 10)}; -(d-2)/(2(d-3)) A^2 = {mp.nstr(-(d - 2) / (2 * (d - 3)) * A1 ** 2, 10)}")
    print("   factor -(d-1)(d-2)/(d-3) at d = 4:", -(4 - 1) * (4 - 2) / (4 - 3))
    print(f"   same formula with no mass at temperature 1 (A = f, B = b, d = 4): {4 * bq * fq - 2 * fq ** 2}; -5/288 = {mpf(-5) / 288}")
