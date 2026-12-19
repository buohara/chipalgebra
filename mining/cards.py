"""The cards: one row for each piece of an L-function found so far.

    python3 mining/cards.py        # rewrites mining/CARDS.md and mining/cards.json (about 2 seconds)

A piece is an L-function that was not split further. Its card holds the count (numbers per prime), the size of
those numbers, the bad primes, the group, what happens at the centre, and every place it was seen. The sources
are the knowledge base in kb/ and the row.json of each mining folder. Nothing is computed here: every entry is
copied from those files, and the mining rows have not been reviewed.
"""
import collections
import datetime
import glob
import json
import os
import re

from sympy import primefactors
from sympy.ntheory.factor_ import core

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIZES = ["1", "√p", "p", "p^(3/2)", "p²", "p^(5/2)", "p^(7/2)", "not determined"]
LADDER = ["very cold", "room temperature", "hot", "nuclear", "hadronic", "electroweak", "gravity", "5D mesh"]
RUNG = {"Ising models": "room temperature", "Semiconductor": "room temperature", "Plasmas": "hot"}
CURVE = re.compile(r"^\d+\.[a-z]+$")                 # an elliptic curve up to isogeny, such as 15.a
FORM = re.compile(r"^(\d+)\.(\d+)\.[a-z]+\.[a-z]+$")   # a modular form, such as 6.4.a.a (level 6, weight 4)
GENUS2 = re.compile(r"^(\d+)\.[a-z]+\.\d+\.\d+$")      # a genus-2 curve, such as 18225.c.54675.1

cards = {}


def from_label(label):
    """Count, size and bad primes that the label itself gives."""
    if CURVE.match(label):
        n = int(label.split(".")[0])
        return dict(count=2, size="√p", conductor=n, bad=primefactors(n))
    m = FORM.match(label)
    if m:
        n, k = int(m.group(1)), int(m.group(2))
        return dict(count=2, size={1: "1", 2: "√p", 3: "p", 4: "p^(3/2)", 5: "p²", 6: "p^(5/2)"}[k], conductor=n, bad=primefactors(n))
    m = GENUS2.match(label)
    if m:
        n = int(m.group(1))
        return dict(count=4, size="√p", conductor=n, bad=primefactors(n))
    raise ValueError(label)


def card(name, count=None, size=None, lmfdb=None, bad=None, conductor=None, group=None, centre=None, note=None):
    c = cards.setdefault(name, dict(id=name, lmfdb=None, count=None, size=None, bad_primes=None, conductor=None,
                                    group=None, centre=None, notes=[], seen=[]))
    for k, v in (("count", count), ("size", size), ("lmfdb", lmfdb), ("bad_primes", bad), ("conductor", conductor),
                 ("group", group), ("centre", centre)):
        if c[k] is None and v is not None:
            c[k] = v
    if note and note not in c["notes"]:
        c["notes"].append(note)
    return c


def labelled(label, **kw):
    d = from_label(label)
    return card(label, d["count"], d["size"], label, d["bad"], d["conductor"], **kw)


def seen(c, system, at, rung, source, times=1, part=None):
    c["seen"].append(dict(system=system, at=at, rung=rung, source=source, times=times, part=part))


def row(folder):
    return json.load(open(f"{ROOT}/mining/{folder}/row.json"))


# ---- the knowledge base: curves of the plane nets ----------------------------------------------------------

def from_kb():
    fibre = {}
    for f in sorted(glob.glob(f"{ROOT}/kb/families/*.json")):
        d = json.load(open(f))
        for fb in d.get("fibres", []):
            lab = fb.get("L-function")
            name = lab or f"curve of conductor {fb['conductor']} ({d['id']} at t = {fb['t']})"
            rank = fb.get("rank")
            centre = None if rank is None else ("no zero" if rank == 0 else f"zero, rank {rank}")
            group = "CM" if "complex" in (fb.get("group") or "") else fb.get("group")
            card(name, 2, "√p", lab, fb.get("primes of the conductor"), fb.get("conductor"), group, centre,
                 None if lab else "above the range of the LMFDB")
            fibre[(d["id"], str(fb["t"]))] = name
    missed = 0
    for f in sorted(glob.glob(f"{ROOT}/kb/systems/*/*.json")):
        d = json.load(open(f))
        for r in d.get("L-function at each value", []):
            name = fibre.get((r.get("family"), str(r.get("t"))))
            if name is None:                      # a special value: the curve degenerates and has no card
                missed += r.get("where") != "special value"
                continue
            sym = next(iter(r))
            seen(cards[name], d["id"], f"{sym} = {r[sym]}", RUNG.get(d["area"], d["area"]), "kb")
    return missed


# ---- the six mining folders ------------------------------------------------------------------------------

def from_crystals():
    x = row("crystals-3d")
    for fam, d in x["families"].items():
        two = x["group, moments of x_p"][fam]["second moment above 1.5"]      # the values where it splits in two
        for r in d["strip"]:
            bad = r.get("bad primes", r.get("bad primes >= 5"))
            group = "two pieces" if str(r["t"]) in two else "O(3)"
            if r.get("curve"):
                base = r["curve"].rstrip("0123456789")
                c = card(r["L-function"], 3, "p", None, bad, None, group, None, f"built from the curve {base}")
                b = labelled(base, group="CM" if r.get("cm") else None)
                seen(b, f"3D net {fam}", f"t = {r['t']}", "room temperature", "mining/crystals-3d",
                     part="through its symmetric square")
            elif "curve" in r:
                c = card(r["L-function"], 3, "p", None, bad, None, group, None,
                         "its base curve is above the range of the LMFDB")
            else:
                c = card(f"3D net {fam} at t = {r['t']}", 3, "p", None, bad, None, group, None,
                         "symmetric square of a curve over a larger field; not in the LMFDB")
            seen(c, f"3D net {fam}", f"t = {r['t']}", "room temperature", "mining/crystals-3d")


def from_electroweak():
    x = row("electroweak-vacuum")
    sector = {v: k for k, v in x["sectors"].items()}
    for r in x["strip"]:
        m = r["M"]
        order = r["order_of_zero_at_2"]
        centre = ("no zero" if order == 0 else f"zero of order {order}") + (", sign +" if r["sign"] == 1 else ", sign −")
        c = card(f"free 4D field at M = {m}", 4, "p^(3/2)", r.get("lmfdb"), r["bad_primes"], r["conductor"], "USp(4)",
                 centre, "not in the LMFDB")
        seen(c, "electroweak vacuum" + (f", {sector[m]}" if m in sector else ""), f"M = {m}", "electroweak",
             "mining/electroweak-vacuum")
    for t in x["transitions"]:
        lab = t["piece"].split()[0]
        seen(labelled(lab), "electroweak vacuum" + (", photon" if t["M"] == 8 else ""), f"M = {t['M']} (transition)",
             "electroweak", "mining/electroweak-vacuum")
    for name, lab in re.findall(r"(photon|W|Z|Higgs) (\d+\.[a-z]+)", x["lower_piece"]):
        seen(labelled(lab), f"electroweak vacuum, {name}", f"M = {x['sectors'][name]}", "electroweak",
             "mining/electroweak-vacuum", times=3, part="lower piece: the plane curve u + v = M, times p")


def from_qed():
    x = row("qed-electron")
    free, magnetic, electric, both = x["rows"]
    c = card("free 4D field at M = 5")
    seen(c, "QED free electron", "m = 1", "electroweak", "mining/qed-electron")
    for st, lab in ((free["strip"][0], "12.4.a.a"), (free["strip"][2], "6.4.a.a")):
        seen(labelled(lab), "QED free electron", f"m = {st['m']} (transition)", "electroweak", "mining/qed-electron")
    seen(labelled(x["measurements"]["lmfdb"]["free, m = 1: plane curve at 5"]["L-function"]), "QED free electron",
         "m = 1", "electroweak", "mining/qed-electron", part="lower piece: the plane curve")
    for r, what, lower in ((magnetic, "magnetic", "768.2.c.a"), (electric, "electric", "16.3.c.a"), (both, "both", None)):
        name = f"electron in half flux ({what}) at m = 1"
        counted = isinstance(r["degree"], int)
        c = card(name, r["degree"] if counted else "16 expected", "p^(3/2)", None, _bad(x, what),
                 None, "not determined" if counted else None, None,
                 "not in the LMFDB" if counted else "not counted: the first good case is out of reach")
        seen(c, f"QED electron, {what} flux", "m = 1", "electroweak", "mining/qed-electron")
        if lower:
            b = labelled(lower, note="the label is fixed up to a twist" if lower.startswith("768") else None)
            seen(b, f"QED electron, {what} flux", "every m", "electroweak", "mining/qed-electron",
                 part="lower piece: the flux plane")
    pc = magnetic["lower_pieces"]["plane curves"]["L-function"]
    seen(labelled(pc), "QED electron, magnetic flux", "m = 1", "electroweak", "mining/qed-electron",
         part="lower piece: the plane curve")


def _bad(x, what):
    v = x["measurements"]["bad_primes"][what]["m=1"]
    return v if isinstance(v, list) else None


def from_su2():
    x = row("su2-background")
    ranks = x["rank"]
    for block, pieces in x["pieces"].items():
        system = f"SU(2) background, {block.replace('_', ' ')}"
        for p in pieces:
            name, part = p["L"], p.get("in")
            if CURVE.match(name) or FORM.match(name):
                centre = None
                if isinstance(ranks.get(name), dict):
                    centre = f"zero of order {ranks[name]['order_at_centre']}, sign −"
                c = labelled(name, group="CM" if p.get("cm") else None, centre=centre)
                seen(c, system, "every M", "electroweak", "mining/su2-background", p["times"], part)
            elif name in ("E_M", "E0_M"):
                lab = p["at_M=8"]
                r = ranks.get(lab)
                c = labelled(lab, centre=None if r is None else f"zero, rank {r}",
                             note=f"one curve of the family {name}: {p['curve']}")
                seen(c, system, "M = 8", "electroweak", "mining/su2-background", p["times"], part)
            else:
                short = name.replace("new: ", "")
                count = p.get("numbers") or f"at most {p['numbers_at_most']}"
                size = "p^(3/2)" if "weight 3" in p.get("form", "") else ("√p" if "genus-3" in name else "not determined")
                c = card(f"SU(2) background, {block.replace('_', ' ')}: {short}", count, size, None, None, None, None,
                         None, "not in the LMFDB" if p.get("lmfdb") == "not found" else "not identified")
                seen(c, system, "every M" if "M" not in short else "one per M", "electroweak", "mining/su2-background",
                     p["times"], part)


def from_strong():
    x = row("strong-su3")
    orders = {}
    for e in x["rank"]["plane check"].values():
        for v in e.values():
            lab, order = v.split(", order ")
            orders[lab] = int(order)
    for e, pieces in x["lmfdb"]["plane check, label and times"].items():
        for name, times in pieces.items():
            lab = name.split()[0]
            at = f"{e} (plane check)"
            if CURVE.match(lab) or GENUS2.match(lab):
                o = orders.get(lab)
                c = labelled(lab, centre=None if o is None else ("no zero" if o == 0 else f"zero of order {o}"),
                             group="SU(2) × SU(2)" if GENUS2.match(lab) else None)
            else:
                twist = "twist" in name
                cond = re.search(r"conductor (\d+)", name)
                c = card(f"SU(3) background, plane check at {e}: genus-2 piece" + (", twisted by −3" if twist else ""),
                         4, "√p", None, None, int(cond.group(1)) if cond else None, None, None,
                         "not looked up" if "not looked up" in name or twist else "not in the LMFDB")
            seen(c, "SU(3) background, one plane", at, "hadronic", "mining/strong-su3", times)
    mult = x["multiplicities"]["plane 12, count over p = 1 mod 3"]
    for name, count, size in (("a0 plus", 6, "p^(3/2)"), ("a0 minus", 10, "p^(3/2)"), ("a2 plus", 6, "√p"),
                              ("a2 minus", 10, "p^(3/2)")):
        c = card(f"SU(3) background, vertex block at M = 0: {name}", count, size, None,
                 x["bad_primes_at_M_0"]["predicted"], None, "symplectic", None,
                 "not in the LMFDB" + ("; it enters times p" if name == "a2 plus" else ""))
        seen(c, "SU(3) background, vertex block", "M = 0", "hadronic", "mining/strong-su3", mult[name.split()[0]],
             f"kind {name.split()[0]} under the centre of SU(3)")


def from_5d():
    x = row("cga-5d")
    free, _, null = x["rows"]
    for m, d in free["by_whole_M"].items():
        if d["special"] or m == "0":
            continue
        c = card(f"free 5D field at M = {m}", 5, "p²", None, [3, 5] + [q for q in d["bad_primes_odd"] if q > 5], None,
                 "O(5)", None, "odd count: not in the LMFDB")
        seen(c, "free field on the 5D mesh", f"M = {m}", "5D mesh", "mining/cga-5d")
    for st in free["strip"]:
        m = st["M"]
        if m == 0:
            for lab, part in (("15.3.d.b", "times p"), ("60.3.b.a", "through its symmetric square, twisted")):
                seen(labelled(lab), "free field on the 5D mesh", "M = 0", "5D mesh", "mining/cga-5d", part=part)
        elif st.get("numbers") == 4:
            c = card(f"free 5D field at M = {m} (massless point)", 4, "p²", None, None, None, None, None,
                     f"not in the LMFDB; its pairs lie in {st['field_of_the_pairs']}")
            seen(c, "free field on the 5D mesh", f"M = {m}", "5D mesh", "mining/cga-5d")
    for st in null["strip"]:
        m = st["M"]
        if "branch (i)" in st:
            lab = st["branch (i)"].split()[-1]
            seen(labelled(lab), "5D cells with the null direction", f"M = {m}", "5D mesh", "mining/cga-5d",
                 part="branch (i)")
        count = int(st["branch (ii)"].split()[0])
        c = card(f"5D cells with the null direction, branch (ii) at M = {m}", count, "p^(3/2)", None, None, None, None,
                 None, "not in the LMFDB")
        seen(c, "5D cells with the null direction", f"M = {m}", "5D mesh", "mining/cga-5d", part="branch (ii)")


# ---- the round of 18 December 2026: 5D mesh (second agent), nuclear, gravity ---------------------------------
def put(c, **kw):
    """Replace fields of a card by later and fuller values."""
    for k, v in kw.items():
        if v is not None:
            c[k] = v


def seen_once(c, system, at, rung, source, times=1, part=None):
    if not any(s["system"] == system and s["at"] == at for s in c["seen"]):
        seen(c, system, at, rung, source, times, part)


def _centre(order, sign):
    parts = []
    if order is not None:
        parts.append("no zero" if order == 0 else f"zero of order {order}")
    if sign in (1, -1):
        parts.append("sign +" if sign == 1 else "sign −")
    return ", ".join(parts) or None


def from_5d2():
    x, src = row("cga-5d-2"), "mining/cga-5d-2"
    for d in x["cards"]:
        name = d["id"]
        if name == "free 5D field at M = 0":
            continue                # it splits there: its cards are 15.3.d.b and 60.3.b.a, from cga-5d
        if d.get("lmfdb"):
            seen(labelled(d["lmfdb"]), "free field on the 3D mesh", "M = 2, the saddle", "room temperature", src)
            continue
        c = card(name, d["count"], d["size"], None, d["bad_primes"], d["conductor"],
                 "O(5)" if d["count"] == 5 else None, d["centre"],
                 "odd count: not in the LMFDB" if d["count"] == 5 else None)
        put(c, bad_primes=d["bad_primes"], conductor=d["conductor"], centre=d["centre"])
        if d.get("guess"):
            c["notes"].append("guess: " + d["guess"])
        seen_once(c, "free field on the 5D mesh", "M = " + name.split("M = ")[1].split(" ")[0], "5D mesh", src)


def from_nuclear():
    x, src, rung = row("nuclear"), "mining/nuclear", "nuclear"
    free, bound = "two free particles on the 4D mesh", "two particles with a contact attraction"
    for d in x["pieces"]:
        name, lab, times = d["L"], d.get("lmfdb"), d.get("times", 1)
        part = ", ".join(w for w in ("by " + d["way"] if d.get("way") else None,
                                     "enters times " + d["with"] if d.get("with") else None,
                                     "kind " + d["label"] if d.get("label") else None) if w)
        if lab:
            seen(labelled(lab, centre=d.get("centre")), bound, d["at"], rung, src, times, part)
        elif name.startswith("free 4D field"):
            if "free 4D field at M = 2" in cards:
                seen(cards["free 4D field at M = 2"], free, "every E, shown at E = 2", rung, src, times, part)
        elif name.startswith("plane curve"):
            seen(labelled("24.a"), free, "every E, shown at E = 2", rung, src, times, part)
        else:
            n = d.get("conductor")
            centre = d.get("centre")
            if centre and d.get("sign") in (1, -1):
                centre += ", sign +" if d["sign"] == 1 else ", sign −"
            c = card(name, d["count"], d["size"], None, d.get("bad_primes") or (primefactors(n) if n else None), n,
                     None, centre, "not in the LMFDB")
            if d.get("values"):
                c["notes"].append("values: " + d["values"])
            seen(c, free if "free" in name and "band" not in name else bound, d.get("at") or "every E", rung, src,
                 times, part)


def from_gravity():
    x, src, rung = row("gravity"), "mining/gravity", "gravity"
    P = x["pieces"]

    def system(key):
        m = re.match(r"N = (\d+)", key)
        mesh = ("dodecahedron" if "dodecahedron" in key else "Klein's surface" if "Klein" in key
                else "cube" if "cube" in key else "{%s,3}" % m.group(1))
        return f"curved mesh ({mesh}) × square net"

    def mult(key):
        m = re.search(r"\(x(\d+)", key) or re.search(r"shells (\d+) and", key)
        return int(m.group(1)) if m else (3 if "T1 and T2" in key else 1)

    for a, fam in P["whole_shells"].items():                         # whole shells: cards of the square net
        for key, d in fam.items():
            if isinstance(d, dict) and d.get("card") and CURVE.match(d["card"]):
                seen(labelled(d["card"]), system(a), f"{a.split()[-1]}, {key.split(' (x')[0]}", rung, src, mult(key),
                     "whole shell")
    for c0, shells in P["spin_2"]["cube spin 2"].items():
        for key, lab in shells.items():
            if CURVE.match(lab):
                seen(labelled(lab), system("cube"), f"spin 2, c = {c0}, shell {key.split(' (x')[0]}", rung, src,
                     mult(key), "whole shell, spin 2")

    def over_field(a, fam, disc, field, count, group, part):         # conjugate shells: a curve over a larger field
        for st in fam["strip"]:
            norm, labs = st["conductor_norm"], st.get("lmfdb")
            labs = labs if isinstance(labs, list) and labs else None
            name = labs[0] if labs else f"curve over {field} of conductor norm {norm} ({a.split(' (x')[0]}, c = {st['c']})"
            c = card(name, count, "√p", labs[0] if labs else None,
                     sorted(set(primefactors(norm)) | set(primefactors(disc))), norm * disc ** 2, group,
                     _centre(st.get("order_of_zero"), st.get("sign")),
                     f"a curve over {field} with conductor of norm {norm}" + ("" if labs else "; no label in the LMFDB"))
            seen(c, system(a), f"{a.split(' (x')[0]}, c = {st['c']}", rung, src, mult(a), part)

    for grp in ("pairs_of_conjugate_shells", "spin_2"):
        for a, fam in P[grp].items():
            if "strip" in fam:
                disc = int(fam["family"]["field"].split(".")[2])
                over_field(a, fam, disc, f"Q(√{core(disc)})", 4, "SU(2) × SU(2) with the swap",
                           "pair of conjugate shells" + (", spin 2" if grp == "spin_2" else ""))
    for a, fam in P["three_conjugate_shells"].items():
        over_field(a, fam, fam["field_disc"], f"the cubic field of discriminant {fam['field_disc']}", 6, None,
                   "three conjugate shells")

    for a, d in P["at_the_centre_of_a_pair"].items():                # the centre of a pair: two cards over Q
        at = a.split(": ", 1)[-1].split(" (")[0]
        for k in d["cards"]:
            if k.get("card") and CURVE.match(k["card"]):
                seen(labelled(k["card"], centre=_centre(k.get("order_of_zero"), k.get("sign"))), system(a), at, rung,
                     src, part="centre of a pair of shells, where the four numbers split in two")

    for pair, rows in P["three_sphere"]["600-cell conjugate shells"].items():     # three curved directions
        for e in rows:
            labs = []
            for l in e.get("lmfdb") or []:                 # one entry per L-function, with the pages that show it
                forms = [re.search(r"holomorphic/(\d+)/(\d+)/([a-z]+)/([a-z]+)$", i) for i in l["instances"]]
                labs += [".".join(m.groups()) for m in forms if m][:1]
            at = f"shells {pair.split(' (')[0]}, c1 = {e['c1']}"
            if len(labs) == 1:
                c = labelled(labs[0])
            else:
                c = card(f"600-cell × time, {at}", 2, "1", None, primefactors(e["conductor"]), e["conductor"], None,
                         None, ("one of " + ", ".join(labs)) if labs else f"{e['kind']}; not in the LMFDB")
            seen(c, "curved mesh (600-cell) × time", at, rung, src, part="pair of conjugate shells")


# ---- the page ----------------------------------------------------------------------------------------------

def esc(s):
    return str(s).replace("|", "\\|")


def systems(c):
    return sorted({s["system"] for s in c["seen"]})


def rungs(c):
    return sorted({s["rung"] for s in c["seen"]})


def where(c, most=4):
    by = collections.OrderedDict()
    for s in c["seen"]:
        by.setdefault(s["system"], []).append(s)
    out = []
    for name, ss in by.items():
        times = max(s["times"] for s in ss)
        out.append(name + (f" ×{times}" if times > 1 else "") + (f" ({len(ss)} values)" if len(ss) > 1 else ""))
    return "; ".join(out[:most]) + (f"; and {len(out) - most} more" if len(out) > most else "")


def bad(c):
    b = c["bad_primes"]
    return "" if b is None else (", ".join(map(str, b)) if isinstance(b, list) else str(b))


def order(c):
    count = c["count"] if isinstance(c["count"], int) else 99
    natural = [int(w) if w.isdigit() else w for w in re.split(r"(\d+)", c["id"])]
    return (SIZES.index(c["size"]), count, c["conductor"] or 10 ** 12, [(isinstance(w, str), w) for w in natural])


def line(c):
    return (f"| {esc(c['id'])} | {c['count']} | {c['size']} | {bad(c)} | {c['group'] or ''} | {c['centre'] or ''} | "
            f"{', '.join(rungs(c))} | {esc(where(c))} |")


HEAD = "| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |\n|---|---|---|---|---|---|---|---|"


def main():
    missed = from_kb()
    for f in (from_crystals, from_electroweak, from_qed, from_su2, from_strong, from_5d, from_5d2, from_nuclear,
              from_gravity):
        f()
    deck = sorted(cards.values(), key=order)
    for c in deck:
        c["rungs"], c["systems"] = rungs(c), systems(c)
    json.dump(deck, open(f"{ROOT}/mining/cards.json", "w"), indent=1, ensure_ascii=False)

    out = ["# The cards", "",
           f"Generated on {datetime.date.today().isoformat()} by `python3 mining/cards.py`. This page is not edited by hand.",
           "",
           "A card is one row for one piece of an L-function, in the way a box of the periodic table holds the numbers of",
           "one element. A piece is an L-function that was not split further. The cards are copied from the knowledge base",
           "and from the `row.json` of each mining folder. The mining rows have not been reviewed.", "",
           "| On the card | Meaning |", "|---|---|",
           "| count | how many numbers each prime gives |",
           "| size | how large those numbers are at the prime p |",
           "| bad primes | the primes where the piece misbehaves |",
           "| group | how the numbers are spread over the primes; CM marks a curve with extra symmetry |",
           "| centre | whether the L-function has a zero at the centre of its strip, and its sign where it was found |",
           "| rung | the rung of the energy ladder where the piece was seen |",
           "| seen in | the systems that contain it; ×n is the number of times it enters one system |", "",
           "Most pieces were attached by equation, and the nuclear rows also attach by value. The same list is in",
           "[cards.json](cards.json) with every value",
           "of the parameter. An agent that finds a piece compares it with this list, and a piece with no counterpart",
           "here is a candidate new element.", ""]

    out += ["## The deck in numbers", "", "| Size | Count | Cards | With a label in the LMFDB | Without |", "|---|---|---|---|---|"]
    tally = collections.OrderedDict()
    for c in deck:
        k = (c["size"], str(c["count"]))
        t = tally.setdefault(k, [0, 0])
        t[0] += 1
        t[1] += bool(c["lmfdb"])
    for (size, count), (n, lab) in tally.items():
        out.append(f"| {size} | {count} | {n} | {lab} | {n - lab} |")
    total, lab = len(deck), sum(bool(c["lmfdb"]) for c in deck)
    out += [f"| all | | {total} | {lab} | {total - lab} |", ""]

    by_rung = collections.Counter(r for c in deck for r in c["rungs"])
    out += ["| Rung | Cards seen there |", "|---|---|"]
    out += [f"| {r} | {n} |" for r, n in by_rung.most_common()]
    empty = [r for r in LADDER if r not in by_rung]
    out += ([f"| {', '.join(empty)} | 0 |"] if empty else []) + [""]

    cross = sorted((c for c in deck if len(c["rungs"]) > 1), key=lambda c: (-len(c["rungs"]), -len(c["systems"]), order(c)))
    out += ["## Pieces seen on more than one rung", "",
            f"{len(cross)} of the {total} pieces were seen on two or more rungs.", "", HEAD]
    out += [line(c) for c in cross] + [""]

    multi = [c for c in deck if len(c["systems"]) > 1 and len(c["rungs"]) == 1]
    out += ["## Pieces seen in more than one system on one rung", "",
            f"{len(multi)} further pieces were seen in two or more systems of the same rung.", "", HEAD]
    out += [line(c) for c in sorted(multi, key=lambda c: (-len(c["systems"]), order(c)))] + [""]

    out += ["## Every card", "", "The cards are sorted by size, then count, then conductor.", ""]
    for size in SIZES:
        group = [c for c in deck if c["size"] == size]
        if not group:
            continue
        out += [f"### Size {size}", "", HEAD] + [line(c) for c in group] + [""]

    plain = {"above the range of the LMFDB", "not in the LMFDB", "odd count: not in the LMFDB", "not identified",
             "symmetric square of a curve over a larger field; not in the LMFDB"}
    noted = [(c, [n for n in c["notes"] if n not in plain]) for c in deck]
    out += ["## Notes", "", "A piece without a label is above the range of the LMFDB, was searched for there and not found, or was",
            "not identified. The reason for each is in [cards.json](cards.json). Further notes follow.", "",
            "| Piece | Note |", "|---|---|"]
    out += [f"| {esc(c['id'])} | {esc('; '.join(notes))} |" for c, notes in noted if notes] + [""]
    open(f"{ROOT}/mining/CARDS.md", "w").write("\n".join(out))

    print(f"{total} cards, {lab} with a label, {total - lab} without; {len(cross)} on more than one rung, "
          f"{len(multi)} more in several systems; knowledge base rows off the special values without a card: {missed}")
    print("by size and count:", {f"{k[0]} x {k[1]}": v[0] for k, v in tally.items()})
    print("by rung:", dict(by_rung))


if __name__ == "__main__":
    main()
