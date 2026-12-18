"""Polynomials with integer coefficients in any number of symbols.

Used to prove identities for all inputs: run a model on symbols instead of numbers and compare
the resulting polynomials. A `Poly` supports just the arithmetic the models use (+, -, *, unary
minus, reduction of coefficients with %), and mixes with plain integers.
"""
from __future__ import annotations


class Poly:
    __slots__ = ("terms",)

    def __init__(self, terms: dict | None = None):
        self.terms = terms or {}   # monomial (sorted tuple of symbol ids) -> nonzero coefficient

    @staticmethod
    def symbol(ident: int) -> "Poly":
        return Poly({(ident,): 1})

    @staticmethod
    def _lift(x) -> "Poly":
        if isinstance(x, Poly):
            return x
        return Poly({(): x} if x else {})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        return self.terms == Poly._lift(other).terms

    def __hash__(self):
        return hash(frozenset(self.terms.items()))

    def __add__(self, other):
        out = dict(self.terms)
        for mono, c in Poly._lift(other).terms.items():
            c += out.get(mono, 0)
            if c:
                out[mono] = c
            else:
                del out[mono]
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({mono: -c for mono, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-Poly._lift(other))

    def __rsub__(self, other):
        return Poly._lift(other) + (-self)

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly({mono: c * other for mono, c in self.terms.items()} if other else {})
        out = {}
        for m1, c1 in self.terms.items():
            for m2, c2 in other.terms.items():
                mono = tuple(sorted(m1 + m2))
                c = out.get(mono, 0) + c1 * c2
                if c:
                    out[mono] = c
                else:
                    del out[mono]
        return Poly(out)

    __rmul__ = __mul__

    def __mod__(self, modulus: int):
        return Poly({mono: c % modulus for mono, c in self.terms.items() if c % modulus})

    def __repr__(self):
        return f"Poly({self.terms})"
