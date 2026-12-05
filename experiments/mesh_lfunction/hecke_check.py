"""The per-prime counts on the mesh's curve (5 = x + 1/x + y + 1/y) versus one explicit 'wave':
   f = q * prod (1-q^n)(1-q^3n)(1-q^5n)(1-q^15n) = sum c_n q^n.
(1) c_p equals the count-derived a_p.  (2) f is an eigen-wave of the 'coarsen by p' operator T_p:
    (T_p f)_n = c_{pn} + p * c_{n/p} = c_p * c_n."""
N = 4000
c = [0] * (N + 1); c[0] = 1
for m in (1, 3, 5, 15):
    for n in range(m, N + 1, m):
        for i in range(N, n - 1, -1): c[i] -= c[i - n]
c = [0] + c[:N]                                   # multiply by q

def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [p for p in range(7, 400) if all(p % d for d in range(2, int(p**0.5) + 1))]
for p in primes:
    a_p = p - 3 - sum(1 + leg((5 - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p))
    assert a_p == c[p], (p, a_p, c[p])
print("counts on the mesh curve equal the coefficients of f for all primes 7..397")
for p in [7, 11, 13, 17, 19, 23]:
    for n in range(1, N // p):
        assert c[p * n] + (p * c[n // p] if n % p == 0 else 0) == c[p] * c[n]
print("f is an eigen-wave of T_p with eigenvalue c_p, for p = 7..23 and all n tested")
print("first coefficients:", c[1:14])
