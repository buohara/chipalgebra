"""Numerical checks of the identities stated in lfunction.tex. Run: python3 scripts/check.py"""
import cmath, math
import numpy as np

def psi(n, p):
    return cmath.exp(2j * math.pi * (n % p) / p)

def leg(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def eps(p):
    return 1 if p % 4 == 1 else 1j

def inv(a, p):
    return pow(a % p, p - 2, p)

def U(t, p):
    """Free evolution on Z/p for time t in F_p (t != 0)."""
    a = inv(2 * t, p)
    n = leg(a, p) * np.conj(eps(p)) / math.sqrt(p)
    x = np.arange(p)
    d = (x[:, None] - x[None, :]) % p
    return n * np.exp(2j * np.pi * ((a * d * d) % p) / p)

def close(a, b, tol=1e-8):
    return np.max(np.abs(np.asarray(a) - np.asarray(b))) < tol

primes = [3, 5, 7, 11, 13, 17, 19, 23]

# 1. Gauss sum, group law, unitarity, spectrum
for p in primes:
    for a in range(1, p):
        G = sum(psi(a * x * x, p) for x in range(p))
        assert close(G, leg(a, p) * eps(p) * math.sqrt(p))
    for t in range(1, p):
        assert close(U(t, p) @ U(t, p).conj().T, np.eye(p))
        for s in range(1, p):
            if (t + s) % p:
                assert close(U(t, p) @ U(s, p), U(t + s, p))
            else:
                assert close(U(t, p) @ U(s, p), np.eye(p))
        x = np.arange(p)
        for k in range(p):
            v = np.exp(2j * np.pi * k * x / p)
            lam = psi(-t * k * k * inv(2, p), p)
            assert close(U(t, p) @ v, lam * v)
print("1 ok: Gauss sums, U(t)U(s)=U(t+s), unitarity, spectrum psi(-t k^2/2)")

# 2. Landsberg-Schaar
for p in range(1, 30):
    for q in range(1, 30):
        lhs = sum(cmath.exp(1j * math.pi * n * n * q / p) for n in range(p)) / math.sqrt(p)
        rhs = cmath.exp(1j * math.pi / 4) / math.sqrt(q) * sum(cmath.exp(-1j * math.pi * n * n * p / q) for n in range(q))
        if (p * q) % 2 == 0:
            assert close(lhs, rhs), (p, q)
print("2 ok: Landsberg-Schaar (pq even form)")
for p in range(1, 30):
    for q in range(1, 30):
        lhs = sum(cmath.exp(2j * math.pi * n * n * q / p) for n in range(p)) / math.sqrt(p)
        rhs = cmath.exp(1j * math.pi / 4) / math.sqrt(2 * q) * sum(cmath.exp(-1j * math.pi * n * n * p / (2 * q)) for n in range(2 * q))
        assert close(lhs, rhs), (p, q)
print("2 ok: Landsberg-Schaar (2q form)")

# 3. Gauss sum of a diagonal quadratic form: eps^n (det/p) p^(n/2); spacetime form
for p in primes[:5]:
    for diag in [(1, -1, -1, -1), (1, 1, 1, -1), (1, 2, 3), (1, 1)]:
        tot = 1
        for a in diag:
            tot *= sum(psi(a * x * x, p) for x in range(p))
        det = 1
        for a in diag: det *= a
        n = len(diag)
        if det % p == 0:
            continue   # form degenerate mod p
        assert close(tot, eps(p) ** n * leg(det, p) * p ** (n / 2))
print("3 ok: quadratic form sums")

# 4. Sum over F_{p^2} of psi(Tr x^2) = -G^2
for p in primes[:6]:
    d = next(d for d in range(2, p) if leg(d, p) == -1)
    S2 = sum(psi(2 * (a * a + d * b * b), p) for a in range(p) for b in range(p))
    G = sum(psi(x * x, p) for x in range(p))
    assert close(S2, -G * G)
print("4 ok: Hasse-Davenport for n=2")

# 5. Kloosterman sums and moments
def kl(a, p):
    return sum(psi(x + a * inv(x, p), p) for x in range(1, p)).real

def eta_product_coeffs(N):
    # f = (eta(t) eta(2t) eta(3t) eta(6t))^2 = q prod (1-q^n)^2 (1-q^2n)^2 (1-q^3n)^2 (1-q^6n)^2
    c = [0] * (N + 1); c[0] = 1
    for m in (1, 2, 3, 6):
        for n in range(m, N + 1, m):
            for _ in range(2):
                for i in range(N, n - 1, -1):
                    c[i] -= c[i - n]
    return [0] + c[:N]   # shift by q

N = 60
af = eta_product_coeffs(N)
print("   f coefficients a_1..a_13:", af[1:14])
for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]:
    K = [kl(a, p) for a in range(1, p)]
    assert all(abs(k) <= 2 * math.sqrt(p) + 1e-9 for k in K)
    M = [round(sum(k ** j for k in K)) for j in range(0, 7)]
    assert M[1] == 1 and M[2] == p * p - p - 1
    assert M[3] == leg(p, 3) * p * p + 2 * p + 1
    assert M[4] == 2 * p ** 3 - 3 * p * p - 3 * p - 1
    assert M[6] == 5 * p ** 4 - 10 * p ** 3 - 9 * p * p - 5 * p - 1 - p * p * af[p]
print("5 ok: Kloosterman bound, moments 1-4, sixth moment with the level 6 form")

# 6. Circle kernel at time s/(2 pi p), s even: coefficients are the finite kernel U_s(j,0)
for p in primes:
    for s_ in range(2, 2 * p, 2):
        if s_ % p == 0: continue
        q = s_ // 2
        cj = np.array([sum(psi(-q * r * r + r * j, p) for r in range(p)) / p for j in range(p)])
        assert close(cj, U(s_, p)[:, 0])
print("6 ok: circle kernel at rational time equals the finite kernel")

# 7. Mass shell k0^2-k1^2-k2^2-k3^2 = c over F_p
for p in [3, 5, 7, 11, 13]:
    sq = np.zeros(p, dtype=np.int64)
    for x in range(p): sq[x * x % p] += 1
    neg = np.zeros(p, dtype=np.int64)
    for x in range(p): neg[-x * x % p] += 1
    def conv(u, v):
        w = np.zeros(p, dtype=np.int64)
        for i in range(p):
            for j in range(p): w[(i + j) % p] += u[i] * v[j]
        return w
    cnt = conv(conv(sq, neg), conv(neg, neg))
    e = leg(-1, p)
    assert cnt[0] == p ** 3 + e * (p * p - p)
    assert all(cnt[c] == p ** 3 - e * p for c in range(1, p))
print("7 ok: mass shell point counts")

# 8. Quartic action: |sum psi(x^2/2 + g x^4)| <= 3 sqrt(p)
for p in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
    for g in range(1, p):
        S = sum(psi(inv(2, p) * x * x + g * x ** 4, p) for x in range(p))
        assert abs(S) <= 3 * math.sqrt(p) + 1e-9
print("8 ok: quartic sums bounded by 3 sqrt(p)")

# 9. Bessel moments against L-values of f (needs mpmath)
try:
    import mpmath as mp
except ImportError:
    mp = None
if mp:
    mp.mp.dps = 25
    NN = 400
    a = eta_product_coeffs(NN)
    A = 2 * mp.pi / mp.sqrt(6)
    def L(s):
        # Lambda(s) = (sqrt 6 / 2 pi)^s Gamma(s) L(f,s) = Lambda(4 - s)
        tot = mp.mpf(0)
        for n in range(1, NN):
            if a[n]:
                x = A * n
                tot += a[n] * (mp.gammainc(s, x) / n ** s + A ** (2 * s - 4) * mp.gammainc(4 - s, x) / n ** (4 - s))
        return tot / mp.gamma(s)
    def mom(i, k):
        return mp.quad(lambda t: mp.besseli(0, t) ** i * mp.besselk(0, t) ** k * t, [0, 1, 5, 20, 60])
    assert abs(mom(1, 5) - mp.pi ** 2 / 2 * L(2)) < 1e-12
    assert abs(mom(2, 4) - mp.pi ** 2 / 2 * L(1)) < 1e-12
    assert abs(mom(2, 4) - mp.mpf(3) / 2 * L(3)) < 1e-12
    print("9 ok: Bessel moments equal L-values to 12 digits")
