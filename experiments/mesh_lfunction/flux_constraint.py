"""A background gauge field changes the constraint itself.
Square mesh, charged field, uniform flux P/Q of a flux quantum through every cell. The two mesh shifts no
longer commute (shift_x shift_y = q shift_y shift_x, q = exp(2 pi i P/Q)); their Q-th powers X, Y still do.
Claim to test: the frequency equation becomes   Pi(M) = X + 1/X + Y + 1/Y   with Pi a polynomial of degree Q fixed by the flux
(whole-number coefficients when Q = 2, 3, 4, 6) -- the same family of curves as with no field, at a shifted parameter."""
import numpy as np, math

def H(P, Q, k1, k2):
    Hm = np.zeros((Q, Q), dtype=complex)
    for n in range(Q):
        Hm[n, n] += 2 * math.cos(k2 + 2 * math.pi * P * n / Q)
        Hm[n, (n + 1) % Q] += np.exp(1j * k1) ; Hm[(n + 1) % Q, n] += np.exp(-1j * k1)
    return Hm

def Pi_poly(P, Q):
    # at Q k1 = Q k2 = pi/2 the two cosines vanish, leaving Pi(E) = det(E - H)
    k1 = k2 = math.pi / (2 * Q)
    Es = np.linspace(-3, 3, Q + 1)
    vals = [np.linalg.det(E * np.eye(Q) - H(P, Q, k1, k2)).real for E in Es]
    c = np.polyfit(Es, vals, Q)
    return np.where(np.abs(c - np.round(c)) < 1e-8, np.round(c), c)

rng = np.random.default_rng(0)
print("flux P/Q    Pi(M)  (coefficients, highest power first)      largest error in  det(M - H) = Pi(M) -/+ 2cos(Q k1) -/+ 2cos(Q k2)")
polys = {}
for P, Q in [(1, 2), (1, 3), (1, 4), (1, 5), (2, 5), (1, 6)]:
    c = Pi_poly(P, Q); polys[(P, Q)] = c
    err = 0; sgn = None
    for s in (1, -1):
        e = 0
        for _ in range(30):
            k1, k2, E = rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi), rng.uniform(-4, 6)
            d = np.linalg.det(E * np.eye(Q) - H(P, Q, k1, k2)).real
            e = max(e, abs(d - (np.polyval(c, E) + s * (2 * math.cos(Q * k1) + 2 * math.cos(Q * k2)))))
        if sgn is None or e < err: err, sgn = e, s
    print("  %d/%d      %-58s %.1e   whole numbers: %s" % (P, Q, [round(float(x), 4) for x in c], err, bool(np.all(np.abs(c - np.round(c)) < 1e-8))))

def mahler(k, n=600):
    a = (np.arange(n) + 0.5) * 2 * math.pi / n
    return np.mean(np.log(np.abs(k - 2 * np.cos(a)[:, None] - 2 * np.cos(a)[None, :])))
def free_energy(P, Q, M, n=240):
    k1s = (np.arange(n) + 0.5) * 2 * math.pi / n; k2s = k1s
    tot = 0.0
    for k1 in k1s:
        for k2 in k2s[::4]:
            tot += math.log(abs(np.linalg.det(M * np.eye(Q) - H(P, Q, k1, k2)).real))
    return tot / (n * len(k2s[::4])) / Q

m5 = 1.50798260227951          # free energy of the no-field mesh at M = 5 = 90 L(E,2)/(4 pi^2)   (earlier result)
print("\nfree energy per site with the field on, against (1/Q) x the no-field value at the shifted parameter:")
for (P, Q), M in [((1, 2), 3.0), ((1, 3), -1.0), ((1, 4), 3.0), ((1, 5), 3.0), ((1, 6), 3.0)]:
    c = polys[(P, Q)]; k = np.polyval(c, M)
    F = free_energy(P, Q, M)
    note = "  = (1/%d) x 1.507982602..., the same L-value as before" % Q if abs(abs(k) - 5) < 1e-9 else ""
    print("  flux %d/%d, M = %4.1f:  Pi(M) = %6.1f   direct = %.9f   (1/Q) m(|Pi(M)|) = %.9f%s" % (P, Q, M, k, F, mahler(abs(k)) / Q, note))
