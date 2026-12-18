"""The systems of the knowledge base, by physics area.

Each system is a net (stage 1) with a field and an operator on its cells (stage 2) and one parameter.
The areas are the user's (2026-12-18): QED, electroweak, strong, nuclear, Ising models, semiconductor, plasmas.
QED, electroweak and strong are taken on the 4D mesh only; they have no entries until the route handles four
step factors. The systems below are all on plane nets.

    semiconductor   an electron hopping between the vertices of a plane net; parameter E, the energy.
                    One entry has a magnetic field: half a unit of flux in every face of the square net.
    plasmas         a screened charge (Debye): (Laplace + K) phi = charge; parameter K = 1 / (screening length)^2
    Ising models    the Ising magnet on a plane net, as a sum over loops (Kac and Ward); parameter v = tanh(J / kT)
"""
import math
from fractions import Fraction

import sympy as sp

from . import equation as eq
from . import nets

AREAS = [("qed", "QED"), ("electroweak", "Electroweak"), ("strong", "Strong"), ("nuclear", "Nuclear"),
         ("ising", "Ising models"), ("semiconductor", "Semiconductor"), ("plasmas", "Plasmas")]
K2 = sp.Symbol("K")
RCSR_OF_BUILTIN = {"square": "sql", "triangular": "hxl", "honeycomb": "hcb", "kagome": "kgm"}
EXAMPLES = {            # general knowledge, not taken from a dataset
    "honeycomb": ["graphene"],
    "kagome": ["kagome metals such as CsV3Sb5 and Fe3Sn2"],
    "lieb": ["the CuO2 plane of the cuprates: copper on the corners, oxygen on the edges"],
}
KNOWN_ISING = {"square": math.sqrt(2) - 1, "triangular": 2 - math.sqrt(3), "honeycomb": 1 / math.sqrt(3),
               "kagome": math.tanh(0.25 * math.log(3 + 2 * math.sqrt(3))),
               "lieb": math.sqrt(math.sqrt(2) - 1)}      # two edges in a row act as one edge with v^2

KINDS = {
    "hopping": dict(
        area="semiconductor", param=eq.E, symbol="E", meaning="energy, in units of the hopping",
        values=[Fraction(n) for n in range(-6, 7)],
        title="Electron hopping on the {net} net",
        cells={"vertices": "the wave, one number per vertex",
               "edges": "one hop per edge, carrying the step factor of the cell it leads to",
               "faces": "nothing: no flux"},
        equation="E psi(vertex) = sum of psi over the neighbours. With step factors X, Y this is the "
                 "characteristic equation of the hopping array.",
        words={"band edge": "band edge", "saddle energy": "saddle energy (the density of states diverges)",
               "two bands touch": "two bands touch"}),
    "flux": dict(
        area="semiconductor", param=eq.E, symbol="E", meaning="energy, in units of the hopping",
        values=[Fraction(n) for n in range(-6, 7)],
        title="Electron on the square net in a magnetic field: {net}",
        cells={"vertices": "the wave, one number per vertex",
               "edges": "the fixed potential of the magnetic field: a sign on each edge, times the step factor",
               "faces": "the flux: the product of the signs round a face is -1, half a unit"},
        equation="E psi(vertex) = sum over the neighbours of (sign of the edge) psi. The potential is fixed, "
                 "not summed over.",
        words={"band edge": "band edge", "saddle energy": "saddle energy", "two bands touch": "two bands touch"}),
    "screening": dict(
        area="plasmas", physical=(0, None), param=K2, symbol="K", meaning="K = kappa^2, the inverse square of the screening length, in mesh units",
        values=[Fraction(n) for n in range(1, 9)],
        title="Screened charge on the {net} net",
        cells={"vertices": "the potential phi and the charge",
               "edges": "the field, the difference of phi along the edge",
               "faces": "nothing"},
        equation="(Laplace + K) phi = charge, with Laplace = (boundary sum) of (difference along edges). "
                 "The equation of the system is where this operator has a wave with no charge.",
        words={"band edge": "band edge",
               "saddle energy": "saddle", "two bands touch": "two bands touch"}),
    "ising": dict(
        area="ising", physical=(-1, 1), param=eq.V, symbol="v", meaning="v = tanh(J / kT): 0 is infinite temperature, 1 is zero temperature",
        values=[Fraction(a, b) for b in range(2, 6) for a in range(1, b) if math.gcd(a, b) == 1],
        title="Ising magnet on the {net} net",
        cells={"vertices": "the spins, summed over",
               "edges": "the coupling: a closed loop of edges weighs v per edge; v < 0 is the antiferromagnet",
               "faces": "nothing"},
        equation="The partition function is a sum over closed loops. Its square is the product over waves of "
                 "P(v; X, Y), the determinant of 1 - v K, where K steps along directed edges and turns by half the angle.",
        words={"touches zero at one wave and does not cross": "critical temperature",
               "band edge": "band edge", "saddle energy": "saddle", "two bands touch": "two bands touch"}),
}


def slug(name):
    return "".join(c if c.isalnum() else "-" for c in name.lower()).replace("--", "-").strip("-")


class System:
    def __init__(self, kind, net):
        self.kind, self.net = kind, net
        k = KINDS[kind]
        self.area, self.param, self.symbol = k["area"], k["param"], k["symbol"]
        self.values, self.words = k["values"], k["words"]
        self.physical = k.get("physical", (None, None))
        self.id = f"{self.area}/{slug(net.name)}"
        self.title = k["title"].format(net=net.name)

    def meaning(self, generic, value):
        """the generic description of a special value, in the words of this area"""
        lo, hi = self.physical
        out = ", ".join(self.words.get(w, w) for w in generic.split(", "))
        if (lo is not None and value < lo - 1e-12) or (hi is not None and value > hi + 1e-12):
            out = ", ".join(generic.split(", ")) + f" (outside the physical range of {self.symbol})"
        return out

    def factors(self):
        if self.kind in ("hopping", "flux"):
            return eq.characteristic(eq.hopping(self.net), eq.E)
        if self.kind == "screening":
            return eq.characteristic(-eq.laplace(self.net), K2)        # det(K + Laplace)
        return eq.ising_equation(self.net)

    def uniform(self, facs):
        """the equation on the uniform wave X = Y = 1, as a polynomial in the parameter"""
        P = sp.Integer(1)
        for fac, mult in facs:
            P *= sum(c.as_expr() for c in fac.values()) ** mult
        return sp.Poly(sp.expand(P), self.param)

    def checks(self, facs):
        """sign and one simple limit, before anything is counted"""
        net = self.net
        out = dict(net.check())
        P = self.uniform(facs)
        real = sorted(float(r) for r in sp.Poly(P.sqf_part(), self.param).real_roots())
        if self.kind == "hopping":
            deg = set(net.degrees())
            if len(deg) == 1:
                out["uniform wave: E = number of neighbours solves the equation"] = bool(P.eval(deg.pop()) == 0)
            out["largest E on the uniform wave"] = round(real[-1], 10)
        elif self.kind == "flux":
            flux = []
            for face in net.faces():
                w = 1
                for b, sgn, _ in face:
                    w *= net.weights[b]
                flux.append(w)
            out["product of the signs round every face is -1"] = all(w == -1 for w in flux)
            out["largest E on the uniform wave"] = round(real[-1], 10)
            out["2 sqrt 2, the top of the band with half a unit of flux"] = round(2 * math.sqrt(2), 10)
        elif self.kind == "screening":
            out["constant potential: K = 0 solves the equation on the uniform wave"] = bool(P.eval(0) == 0)
            out["no solution with K > 0 on the uniform wave"] = not any(r > 1e-9 for r in real)
        else:
            inside = [r for r in real if 1e-9 < r < 1 - 1e-9]
            out["smallest v in (0, 1) solving the equation on the uniform wave"] = round(inside[0], 10) if inside else None
            if net.name in KNOWN_ISING:
                out["known critical v"] = round(KNOWN_ISING[net.name], 10)
                out["agree"] = bool(inside and abs(inside[0] - KNOWN_ISING[net.name]) < 1e-9)
        return out

    def header(self):
        net, k = self.net, KINDS[self.kind]
        c = net.counts()
        entry = {
            "id": self.id, "area": dict(AREAS)[self.area], "title": self.title,
            "net": {"name": net.name, "source": net.source, "vertices": c["vertices"], "edges": c["edges"],
                    "faces": c["faces"], "face sizes": c["face sizes"], "neighbours": sorted(set(c["degrees"])),
                    "cell (a, b, angle)": [round(v, 6) for v in net.cell]},
            "cells": k["cells"], "equation": k["equation"],
            "parameter": {"symbol": self.symbol, "meaning": k["meaning"]},
        }
        if net.name in RCSR_OF_BUILTIN:
            entry["net"]["RCSR symbol"] = RCSR_OF_BUILTIN[net.name]
        if net.info:
            entry["net"].update({key: v for key, v in net.info.items() if v not in ([], None, "")})
        if net.name in EXAMPLES and self.kind == "hopping":
            entry["examples (general knowledge, not from a dataset)"] = EXAMPLES[net.name]
        return entry


def all_systems(rcsr=True, max_sites=6):
    """(systems, RCSR nets skipped and why)"""
    B = nets.builtin()
    plain = ["square", "triangular", "honeycomb", "kagome", "lieb"]
    out = [System("ising", B[n]) for n in ("square", "triangular", "honeycomb", "lieb")]     # kagome: over 240 s
    out += [System("hopping", B[n]) for n in plain]
    out += [System("flux", B["square, half flux"])]
    out += [System("screening", B[n]) for n in plain]
    skipped = []
    if rcsr:
        R, skipped = nets.rcsr_nets(max_sites)
        twins = set(RCSR_OF_BUILTIN.values())
        for name in sorted(R, key=lambda n: (len(R[n].sites), n)):
            if name in twins:
                continue
            out.append(System("hopping", R[name]))
            if len(set(R[name].degrees())) > 1:              # on a regular net screening is hopping shifted
                out.append(System("screening", R[name]))
    return out, skipped
