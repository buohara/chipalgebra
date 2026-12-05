"""One-loop photon self-energy of massless QED in two dimensions on an N x N mesh.
Known continuum result (Schwinger): Pi_mu_nu(q) = (e^2/pi)(delta_mu_nu - q_mu q_nu / q^2) per fermion species,
i.e. the photon gets mass^2 = e^2/pi. The simplest mesh derivative describes 4 species at once in 2D,
so the mesh value should approach 4/pi in units of e^2.

Pi_mu_nu(q)/e^2 = (1/N^2) sum_k { delta_mu_nu 2 s_mu^2/s^2 + 2 c_mu c_nu [s_mu s'_nu + s_nu s'_mu - delta_mu_nu s.s'] / (s^2 s'^2) }
with s = sin k, s' = sin(k+q), c_mu = cos(k_mu + q_mu/2), fermion momenta k = 2 pi (j + 1/2)/N.
The same sum is evaluated (a) in floating point and (b) exactly in F_p, where sin and cos are built from a root of unity."""
import math, itertools

def pi_float(N, n):
    q = [2 * math.pi * x / N for x in n]
    P = [[0.0, 0.0], [0.0, 0.0]]
    for j in itertools.product(range(N), repeat=2):
        k = [2 * math.pi * (x + 0.5) / N for x in j]
        s = [math.sin(x) for x in k]; sp = [math.sin(k[i] + q[i]) for i in range(2)]
        c = [math.cos(k[i] + q[i] / 2) for i in range(2)]
        s2, sp2, ssp = s[0]**2 + s[1]**2, sp[0]**2 + sp[1]**2, s[0]*sp[0] + s[1]*sp[1]
        for a in range(2):
            for b in range(2):
                t = 2 * c[a] * c[b] * (s[a]*sp[b] + s[b]*sp[a] - (a == b) * ssp) / (s2 * sp2)
                if a == b: t += 2 * s[a]**2 / s2
                P[a][b] += t / N**2
    return P

def pi_mod(N, n, p):
    """Same sum in F_p. Needs p = 1 mod 4N. Angles are multiples of 2 pi/4N: k = 2(2j+1), q = 4n, q/2 = 2n units."""
    for g in range(2, p):
        z = pow(g, (p - 1) // (4 * N), p)
        if pow(z, 2 * N, p) == p - 1: break
    zi, inv = pow(z, -1, p), lambda a: pow(a, -1, p)
    i_unit, half = pow(z, N, p), inv(2)                       # i = z^N
    sin = lambda u: (pow(z, u % (4*N), p) - pow(zi, u % (4*N), p)) * half * inv(i_unit) % p
    cos = lambda u: (pow(z, u % (4*N), p) + pow(zi, u % (4*N), p)) * half % p
    P = [[0, 0], [0, 0]]
    for j in itertools.product(range(N), repeat=2):
        u = [2 * (2 * x + 1) for x in j]
        s = [sin(x) for x in u]; sp = [sin(u[i] + 4 * n[i]) for i in range(2)]
        c = [cos(u[i] + 2 * n[i]) for i in range(2)]
        s2, sp2, ssp = (s[0]**2 + s[1]**2) % p, (sp[0]**2 + sp[1]**2) % p, (s[0]*sp[0] + s[1]*sp[1]) % p
        if s2 == 0 or sp2 == 0: return None
        for a in range(2):
            for b in range(2):
                t = 2 * c[a] * c[b] * (s[a]*sp[b] + s[b]*sp[a] - (a == b) * ssp) * inv(s2 * sp2 % p)
                if a == b: t += 2 * s[a]**2 * inv(s2)
                P[a][b] = (P[a][b] + t) % p
    nn = inv(N * N)
    qhat = [2 * sin(2 * x) % p for x in n]                    # 2 sin(q/2)
    return [[x * nn % p for x in row] for row in P], qhat

if __name__ == "__main__":
    print("target 4/pi = %.10f" % (4 / math.pi))
    for n in [(1, 0), (2, 0), (1, 1)]:
        print("photon momentum n =", n)
        for N in [8, 16, 32, 64, 128, 256]:
            P = pi_float(N, n)
            q = [2 * math.sin(math.pi * x / N) for x in n]
            trans = max(abs(q[0] * P[0][b] + q[1] * P[1][b]) for b in range(2))
            print("  N=%4d  Pi11=% .8f  Pi12=% .8f  Pi22=% .8f   trace=%.8f   |q.Pi|=%.1e" % (N, P[0][0], P[0][1], P[1][1], P[0][0] + P[1][1], trans))
    # exact check of gauge invariance in F_p
    def isprime(m): return m > 1 and all(m % d for d in range(2, math.isqrt(m) + 1))
    for N in (8, 16, 32):
        p = 10**6 - (10**6 % (4 * N)) + 1
        while not isprime(p): p += 4 * N
        for n in [(1, 0), (2, 0), (1, 1), (3, 2)]:
            r = pi_mod(N, n, p)
            if r is None: continue
            P, qh = r
            assert all((qh[0] * P[0][b] + qh[1] * P[1][b]) % p == 0 for b in range(2))
    print("gauge invariance  sum_mu 2 sin(q_mu/2) Pi_mu_nu = 0  holds exactly in F_p (N = 8, 16, 32)")
