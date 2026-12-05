"""Spacetime algebra with exact coefficients. A multivector is a dict {blade bitmask: coefficient}.
Coefficients may be Fractions or integers reduced mod a prime (pass mod=p)."""
from fractions import Fraction
SIG = [1, -1, -1, -1]                      # gamma_0^2 = 1, gamma_k^2 = -1

def _blade_mul(a, b):
    sign, x = 1, a >> 1
    while x:                               # count swaps needed to sort
        if bin(x & b).count("1") & 1: sign = -sign
        x >>= 1
    for i in range(4):
        if a & b & (1 << i): sign *= SIG[i]
    return a ^ b, sign

def mul(A, B, mod=None):
    out = {}
    for a, x in A.items():
        for b, y in B.items():
            c, s = _blade_mul(a, b)
            out[c] = out.get(c, 0) + s * x * y
    if mod: out = {k: v % mod for k, v in out.items()}
    return {k: v for k, v in out.items() if v != 0}

def add(A, B, sB=1, mod=None):
    out = dict(A)
    for b, y in B.items(): out[b] = out.get(b, 0) + sB * y
    if mod: out = {k: v % mod for k, v in out.items()}
    return {k: v for k, v in out.items() if v != 0}

def prod(*Ms, mod=None):
    out = {0: 1}
    for M in Ms: out = mul(out, M, mod)
    return out

scalar = lambda A: A.get(0, 0)
vec = lambda comps: {1 << i: c for i, c in enumerate(comps) if c != 0}     # upper components v^mu on gamma_mu
gam = lambda mu: {1 << mu: 1}
gam_up = lambda mu: {1 << mu: SIG[mu]}
dot = lambda u, v: sum(SIG[i] * u[i] * v[i] for i in range(4))
