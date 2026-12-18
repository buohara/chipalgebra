"""Algebra families: each one knows the algebraic model, circuit model, architectures and RTL
for a class of algebras, and is selected by the theories a spec includes."""
from __future__ import annotations

from ..spec import Module, SpecError
from .clifford import CliffordFamily
from .gf2m import GF2mFamily
from .ntt import NttFamily

FAMILIES = [NttFamily, CliffordFamily, GF2mFamily]


def resolve(module: Module):
    params = {}
    for inc in module.includes:
        if inc.theory in params:
            raise SpecError(f"theory {inc.theory} included twice")
        params[inc.theory] = inc.params
    if not params:
        raise SpecError(f"module {module.name} includes no theory")
    for fam in FAMILIES:
        if set(params) & fam.theories:
            extra = set(params) - fam.theories
            if extra:
                raise SpecError(f"cannot combine {sorted(extra)} with {sorted(fam.theories)}")
            return fam(params)
    known = sorted(t for fam in FAMILIES for t in fam.theories)
    raise SpecError(f"unknown theory {sorted(params)[0]} (known: {', '.join(known)})")
