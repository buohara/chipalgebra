import pytest

from chipalgebra.families import resolve
from chipalgebra.model import typecheck
from chipalgebra.spec import SpecError, Term, parse

GOOD = """
fmod TINY-NTT is            --- comment
  including ZMOD{q: 17} .
  including NTT{n: 8} .
  vars A B : Elt .
  var V : Vec .
  eq [comm] : mul(A, B) = mul(B, A) .
  eq intt(ntt(V)) = V .
endfm
"""


def test_parse():
    m = parse(GOOD)
    assert m.name == "TINY-NTT"
    assert [(i.theory, i.params) for i in m.includes] == [("ZMOD", {"q": 17}), ("NTT", {"n": 8})]
    assert m.vars == {"A": "Elt", "B": "Elt", "V": "Vec"}
    assert m.equations[0].label == "comm"
    assert m.equations[1].lhs == Term("intt", (Term("ntt", (Term("V"),)),))
    typecheck(m, resolve(m))


@pytest.mark.parametrize("bad, message", [
    (GOOD.replace("mul(B, A) .", "mul(B, A)"), "expected '.'"),
    (GOOD.replace("mul(B, A)", "mul(B, V)"), "has sort Vec, expected Elt"),
    (GOOD.replace("mul(B, A)", "ntt(V)"), "different sorts"),
    (GOOD.replace("mul(B, A)", "frob(B)"), "unknown operator 'frob'"),
    (GOOD.replace("q: 17", "q: 15"), "not prime"),
    (GOOD.replace("n: 8", "n: 32"), "does not divide"),
    (GOOD.replace("ZMOD{q: 17}", "GROUP"), "cannot combine"),
])
def test_errors(bad, message):
    with pytest.raises(SpecError, match=message):
        m = parse(bad)
        typecheck(m, resolve(m))
