"""The knowledge base: one entry per system and one per family, written by running the route.

    kb/systems/<area>/<net>.json     a system: cells, equation, checks, factors, special values, L-function at
                                     each value of the parameter
    kb/families/<name>.json          a family of curves: equation, special values, and for each curve its label,
                                     numbers per prime, group, and what its values read
    kb/INDEX.md, kb/LFUNCTIONS.md    tables generated from the entries
    kb/cache/lmfdb_curves.json       answers of the LMFDB, kept so that a rebuild does not ask again

Every number in an entry is computed by `python3 -m route build`; the entry carries the date. Nothing is edited
by hand. `python3 -m route check` rebuilds everything elsewhere and reports what changed.
"""
import datetime
import json
import os
import shutil
import sys
import time
from fractions import Fraction

import sympy as sp

from . import equation as eq
from . import family, identify, systems

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KB = os.path.join(ROOT, "kb")
T = family.T


def text(expr):
    return str(expr).replace("**", "^")


def plain(o):
    """whole numbers and fractions of sympy, written as JSON numbers and text"""
    return int(o) if getattr(o, "is_Integer", False) else str(o)


def dump(entry, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(entry, f, indent=1, default=plain)


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- special values of a system
def pull_back(sysm, fac, tmap, fam):
    """values of the system's parameter where its curve degenerates: t(parameter) = a special value of the family"""
    waves = family.Waves(fac, sysm.param)
    out = []
    for s in fam.special:
        num = sp.Poly(sp.numer(sp.together(tmap - sp.Rational(s.numerator, s.denominator))), sysm.param)
        if num.degree() < 1:
            continue
        for f, mult in num.factor_list()[1]:
            if f.degree() == 1:
                roots = [(-f.all_coeffs()[1] / f.all_coeffs()[0], None)]
            else:
                roots = [(r, text(f.as_expr())) for r in f.real_roots()]
            for r, pol in roots:
                item = {sysm.symbol: str(r) if pol is None else f"{float(r):.10f}", "t": str(s)}
                if pol is not None:
                    item["root of"] = pol
                if mult > 1:
                    item["times"] = int(mult)
                item["meaning"] = sysm.meaning(waves.meaning(float(r)), float(r))
                out.append((float(r), item))
    return [item for _, item in sorted(out, key=lambda x: x[0])]


def own_special(sysm, fam):
    out = []
    for s in fam.special:
        out.append((float(s), {sysm.symbol: str(s), "meaning": sysm.meaning(fam.waves.meaning(s), float(s))}))
    for other in fam.special_other:
        for r in other["real roots"]:
            out.append((r, {sysm.symbol: f"{r:.10f}", "root of": other["roots of"].replace("t", sysm.symbol),
                            "meaning": sysm.meaning(fam.waves.meaning(r), r)}))
    return [item for _, item in sorted(out, key=lambda x: x[0])]


def brief(f):
    """the part of a family's curve that a system entry repeats"""
    return {k: f.get(k) for k in ("where", "L-function", "label", "conductor", "rank", "lookup") if f.get(k) is not None or k in ("L-function",)}


# ---------------------------------------------------------------- the build
def build(out=KB, rcsr=True, only=None):
    t_start = time.time()
    date = datetime.date.today().isoformat()
    stamp = {"written by": "python3 -m route build", "date": date}
    syss, skipped = systems.all_systems(rcsr=rcsr)
    if only:
        syss = [s for s in syss if any(o in s.id for o in only)]
    shared, families, entries = {}, [], []
    names = {}                                   # the two families of the plain nets are named after them
    for s0 in syss:
        if s0.kind == "hopping" and s0.net.name in ("square", "triangular"):
            names[eq.standard_form(eq.split_family(s0.factors()[0][0], s0.param)[0])[0]] = s0.net.name

    for sysm in syss:
        t0 = time.time()
        entry = sysm.header()
        try:
            facs = sysm.factors()
            entry["checks before counting"] = sysm.checks(facs)
        except Exception as e:
            entry["error"] = f"stage 2 fails: {str(e)[:200]}"
            entries.append((sysm, entry, []))
            log(f"{sysm.id}: {entry['error']}")
            continue
        parts, live = [], []
        for n, (fac, mult) in enumerate(facs):
            if eq.is_flat(fac):
                parts.append({"kind": "no X, Y" if sysm.kind == "ising" else "flat band",
                              "equation": f"{text(fac[(0, 0)].as_expr())} = 0", "multiplicity": mult})
                continue
            split = eq.split_family(fac, sysm.param)
            if split:
                key, tau, index = eq.standard_form(split[0])
                if key not in shared:
                    shared[key] = family.Family(names.get(key, systems.slug(sysm.net.name)), family.fixed(tau), key=key, tau=tau)
                    families.append(shared[key])
                fam, tmap = shared[key], sp.factor(split[1])
                fam.systems.append({"system": sysm.id, "map": f"t = {text(tmap)}"})
                part = {"kind": "shared family", "family": fam.name, "map": f"t = {text(tmap)}", "multiplicity": mult}
                if index > 1:
                    part["sublattice index"] = index
                    part["note"] = f"the step factors enter only through a sublattice of index {index}"
                live.append((fac, fam, tmap))
            else:
                F, index = family.reduce_lattice({k: sp.Poly(c.as_expr().subs(sysm.param, T), T) for k, c in fac.items()})
                name = f"{systems.slug(sysm.net.name)}-{sysm.kind}" + (f"-{n + 1}" if sum(1 for f, _ in facs if not eq.is_flat(f)) > 1 else "")
                fam = family.Family(name, F, index=index)
                fam.own = True
                fam.systems.append({"system": sysm.id, "map": f"t = {sysm.symbol}"})
                families.append(fam)
                part = {"kind": "family of its own", "family": name, "genus (whole points inside the picture)": fam.genus,
                        "terms": len(F), "multiplicity": mult}
                if fam.genus != 1:
                    part["note"] = (f"a curve of genus {fam.genus} has a characteristic equation of degree {2 * fam.genus} "
                                    "at each prime; not counted yet") if fam.genus > 1 else "genus 0: no L-function of its own"
                elif fam.ell is None:
                    part["note"] = "standard form not found"
                live.append((fac, fam, None))
            parts.append(part)
        entry["factors of the equation"] = parts
        entries.append((sysm, entry, live))
        log(f"{sysm.id}: stage 2 in {time.time() - t0:.1f} s; " + "; ".join(p.get("family", p["kind"]) + (" " + p["map"] if "map" in p else "") for p in parts))

    # stages 3 to 6: the curves each system reaches, and the families' own ranges
    for fam in families:
        if fam.ell is None:
            continue
        if not getattr(fam, "own", False):
            for t in fam.default_range():
                fam.fibre(t)
            log(f"family {fam.name}: {len(fam.fibres)} curves on its own range, {time.time() - t_start:.0f} s")
    for sysm, entry, live in entries:
        t0 = time.time()
        specials, rows = [], []
        for fac, fam, tmap in live:
            if fam.ell is None:
                continue
            own = getattr(fam, "own", False)
            specials += own_special(sysm, fam) if own else pull_back(sysm, fac, tmap, fam)
            for val in sysm.values:
                if own:
                    t = val
                else:
                    tv = tmap.subs(sysm.param, sp.Rational(val.numerator, val.denominator))
                    if not tv.is_rational:
                        continue
                    t = Fraction(int(tv.p), int(tv.q))
                f = fam.fibre(t, density=not own, twists=not own)
                row = {sysm.symbol: str(val), "family": fam.name, "t": str(t)}
                row.update(brief(f) if f else {"where": "special value" if t in fam.special else "no curve"})
                rows.append(row)
        if "error" not in entry:
            entry["special values"] = specials
            entry["L-function at each value"] = rows
        entry["provenance"] = stamp
        if rows:
            log(f"{sysm.id}: {len(rows)} values in {time.time() - t0:.1f} s")
    identify.save()

    # write
    for sub in ("systems", "families"):
        shutil.rmtree(os.path.join(out, sub), ignore_errors=True)
    for sysm, entry, _ in entries:
        dump(entry, os.path.join(out, "systems", sysm.id + ".json"))
    fam_entries = []
    for fam in families:
        e = fam.entry()
        e["shared"] = not getattr(fam, "own", False)
        e["provenance"] = stamp
        fam_entries.append(e)
        dump(e, os.path.join(out, "families", fam.name + ".json"))
    sys_entries = [e for _, e, _ in entries]
    from . import report
    report.write(out, sys_entries, fam_entries, skipped, date)
    log(f"built {len(sys_entries)} systems and {len(fam_entries)} families in {time.time() - t_start:.0f} s")
    return sys_entries, fam_entries


# ---------------------------------------------------------------- the check
def load(folder):
    out = {}
    for sub in ("systems", "families"):
        for base, _, files in os.walk(os.path.join(folder, sub)):
            for name in files:
                if name.endswith(".json"):
                    path = os.path.join(base, name)
                    e = json.load(open(path))
                    e.pop("provenance", None)
                    out[os.path.relpath(path, folder)] = e
    return out


def differences(a, b, path=""):
    if type(a) != type(b):
        return [path]
    if isinstance(a, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            out += [f"{path}/{k}"] if k not in a or k not in b else differences(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list):
        if len(a) != len(b):
            return [path + " (length)"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, f"{path}[{i}]")]
    if isinstance(a, float):
        return [] if abs(a - b) <= 1e-9 * max(1.0, abs(a)) else [path]
    return [] if a == b else [path]


def check():
    """rebuild everything in a scratch folder and report every entry that differs from the one kept"""
    import tempfile
    tmp = tempfile.mkdtemp(prefix="route-check-")
    build(out=tmp)
    old, new = load(KB), load(tmp)
    changed = 0
    for name in sorted(set(old) | set(new)):
        if name not in old or name not in new:
            print(("only in the rebuild: " if name in new else "missing from the rebuild: ") + name)
            changed += 1
            continue
        d = differences(old[name], new[name])
        if d:
            changed += 1
            print(f"{name}: {len(d)} differences, first: {d[:3]}")
    print(f"{len(new)} entries rebuilt, {changed} differ")
    shutil.rmtree(tmp, ignore_errors=True)
    return changed
