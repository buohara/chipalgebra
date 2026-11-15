"""Parser for `.calg` algebra specifications (a Maude-flavoured functional-module subset).

    fmod NAME is
      including THEORY{key: value, ...} .
      vars A B : Sort .
      eq [label] : lhs = rhs .
    endfm

Terms are prefix applications `op(t1, ..., tn)`, identifiers, or integer numerals.
`---` starts a comment that runs to end of line.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field


class SpecError(Exception):
    pass


@dataclass(frozen=True)
class Term:
    head: str
    args: tuple = ()

    def __str__(self) -> str:
        if not self.args:
            return self.head
        return f"{self.head}({', '.join(str(a) for a in self.args)})"

    def symbols(self):
        """Yield the head of every leaf (variables, constants, numerals)."""
        if not self.args:
            yield self.head
        for a in self.args:
            yield from a.symbols()


@dataclass
class Include:
    theory: str
    params: dict


@dataclass
class Equation:
    lhs: Term
    rhs: Term
    label: str | None
    line: int

    def __str__(self) -> str:
        return f"{self.lhs} = {self.rhs}"


@dataclass
class Module:
    name: str
    includes: list = field(default_factory=list)
    vars: dict = field(default_factory=dict)  # variable name -> sort name
    equations: list = field(default_factory=list)


_TOKEN = re.compile(r"\s*(?:(\d+)|([A-Za-z_][A-Za-z0-9_\-]*)|(\S))")


def _tokenize(text: str):
    toks = []
    for lineno, line in enumerate(text.splitlines(), 1):
        line = line.split("---", 1)[0]
        pos = 0
        while True:
            m = _TOKEN.match(line, pos)
            if not m:
                break
            pos = m.end()
            kind = "num" if m.group(1) else "id" if m.group(2) else "punct"
            toks.append((kind, m.group(m.lastindex), lineno))
    return toks


class _Parser:
    def __init__(self, toks):
        self.toks = toks
        self.pos = 0

    def _peek(self):
        if self.pos >= len(self.toks):
            last = self.toks[-1][2] if self.toks else 1
            return ("eof", "<end of file>", last)
        return self.toks[self.pos]

    def fail(self, msg):
        _, text, line = self._peek()
        raise SpecError(f"line {line}: {msg} (at '{text}')")

    def at(self, text):
        return self._peek()[1] == text and self._peek()[0] != "eof"

    def accept(self, text):
        if self.at(text):
            self.pos += 1
            return True
        return False

    def expect(self, text):
        if not self.accept(text):
            self.fail(f"expected '{text}'")

    def take(self, kind):
        tok = self._peek()
        if tok[0] != kind:
            self.fail("expected a number" if kind == "num" else "expected an identifier")
        self.pos += 1
        return tok[1]

    def line(self):
        return self._peek()[2]

    def term(self) -> Term:
        tok = self._peek()
        if tok[0] not in ("id", "num"):
            self.fail("expected a term")
        self.pos += 1
        args = []
        if tok[0] == "id" and self.accept("("):
            while True:
                args.append(self.term())
                if self.accept(")"):
                    break
                self.expect(",")
        return Term(tok[1], tuple(args))


def parse(text: str) -> Module:
    p = _Parser(_tokenize(text))
    p.expect("fmod")
    mod = Module(p.take("id"))
    p.expect("is")
    while not p.at("endfm"):
        line = p.line()
        kw = p.take("id")
        if kw in ("including", "protecting", "extending"):
            inc = Include(p.take("id"), {})
            if p.accept("{"):
                while True:
                    key = p.take("id")
                    p.expect(":")
                    tok = p._peek()
                    if tok[0] == "num":
                        inc.params[key] = int(p.take("num"))
                    else:
                        inc.params[key] = p.take("id")
                    if p.accept("}"):
                        break
                    p.expect(",")
            mod.includes.append(inc)
        elif kw in ("var", "vars"):
            names = []
            while not p.at(":"):
                names.append(p.take("id"))
            p.expect(":")
            sort = p.take("id")
            if not names:
                p.fail("variable declaration without names")
            for n in names:
                if n in mod.vars:
                    raise SpecError(f"line {line}: variable '{n}' declared twice")
                mod.vars[n] = sort
        elif kw == "eq":
            label = None
            if p.accept("["):
                label = p.take("id")
                p.expect("]")
                p.expect(":")
            lhs = p.term()
            p.expect("=")
            rhs = p.term()
            mod.equations.append(Equation(lhs, rhs, label, line))
        else:
            raise SpecError(f"line {line}: unknown statement '{kw}'")
        p.expect(".")
    p.expect("endfm")
    if p._peek()[0] != "eof":
        p.fail("unexpected text after 'endfm'")
    return mod


def parse_file(path) -> Module:
    with open(path) as f:
        return parse(f.read())
