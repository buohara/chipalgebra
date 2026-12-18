"""Generic machinery that works on any model of a spec.

A *model* is any object with:
    sorts                 set of sort names it interprets
    sample(sort, rng)     a random value of that sort
    const(name)           value of a named constant or numeral (KeyError if unknown)
    apply(op, args)       apply an operator to already-evaluated arguments

Circuit models additionally provide `encode(sort, algebraic_value)`.
Values must support `==`.
"""
from __future__ import annotations

from dataclasses import dataclass

from .spec import Module, SpecError, Term


def sort_of(term: Term, variables: dict, family) -> str:
    """Infer the sort of a term, raising SpecError if it is ill-formed."""
    if not term.args:
        if term.head in variables:
            return variables[term.head]
        if term.head in family.consts:
            return family.consts[term.head]
        if term.head.isdigit():
            return family.numeral_sort
        raise SpecError(f"unknown symbol '{term.head}'")
    if term.head not in family.signature:
        raise SpecError(f"unknown operator '{term.head}'")
    arg_sorts, result = family.signature[term.head]
    if len(arg_sorts) != len(term.args):
        raise SpecError(f"'{term.head}' takes {len(arg_sorts)} argument(s), got {len(term.args)}")
    for want, arg in zip(arg_sorts, term.args):
        got = sort_of(arg, variables, family)
        if got != want:
            raise SpecError(f"in '{term}': argument '{arg}' has sort {got}, expected {want}")
    return result


def typecheck(module: Module, family) -> None:
    for name, sort in module.vars.items():
        if sort not in family.sorts:
            raise SpecError(f"variable '{name}' has unknown sort '{sort}'")
    for eq in module.equations:
        try:
            left = sort_of(eq.lhs, module.vars, family)
            right = sort_of(eq.rhs, module.vars, family)
        except SpecError as e:
            raise SpecError(f"line {eq.line}: {e}") from None
        if left != right:
            raise SpecError(f"line {eq.line}: sides have different sorts ({left} vs {right})")


def evaluate(term: Term, env: dict, model):
    if not term.args:
        if term.head in env:
            return env[term.head]
        return model.const(term.head)
    return model.apply(term.head, [evaluate(a, env, model) for a in term.args])


@dataclass
class EqResult:
    label: str
    equation: str
    trials: int
    ok: bool
    counterexample: dict | None = None

    def as_dict(self):
        d = {"label": self.label, "equation": self.equation, "trials": self.trials, "ok": self.ok}
        if self.counterexample is not None:
            d["counterexample"] = {k: repr(v) for k, v in self.counterexample.items()}
        return d


def check_equations(module: Module, model, rng, trials: int) -> list[EqResult]:
    """Test every equation of the module on random assignments drawn from `model`."""
    results = []
    for idx, eq in enumerate(module.equations):
        names = sorted({s for s in (*eq.lhs.symbols(), *eq.rhs.symbols()) if s in module.vars})
        n = trials if names else 1
        res = EqResult(eq.label or f"eq{idx + 1}", str(eq), n, True)
        for _ in range(n):
            env = {v: model.sample(module.vars[v], rng) for v in names}
            if evaluate(eq.lhs, env, model) != evaluate(eq.rhs, env, model):
                res.ok = False
                res.counterexample = env
                break
        results.append(res)
    return results


def check_agreement(alg, circ, family, rng, trials: int) -> list[dict]:
    """Check encode(op_algebraic(x...)) == op_circuit(encode(x)...) for every hardware operator."""
    results = []
    for op in family.hw_ops:
        arg_sorts, result_sort = family.signature[op]
        ok = True
        for _ in range(trials):
            args = [alg.sample(s, rng) for s in arg_sorts]
            want = circ.encode(result_sort, alg.apply(op, args))
            got = circ.apply(op, [circ.encode(s, a) for s, a in zip(arg_sorts, args)])
            if want != got:
                ok = False
                break
        results.append({"op": op, "trials": trials, "ok": ok})
    return results
