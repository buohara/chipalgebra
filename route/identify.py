"""Stage 5, identify: look a curve up in the LMFDB (the public database of L-functions), with a local cache.

The LMFDB publishes a read-only copy of its database for direct connections (https://www.lmfdb.org/api/options);
its web interface answers automated requests with a challenge page, so the copy is what is used here. A curve
is found by its conductor and matched by its five coefficients. The label of its isogeny class (for example
15.a) names its L-function: curves in one class share it. The answer for each curve asked about is kept in
kb/cache/lmfdb_curves.json, so a rebuild does not ask again and works without a network (ROUTE_OFFLINE=1
forbids asking).
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "kb", "cache", "lmfdb_curves.json")
MIRROR = dict(host="devmirror.lmfdb.xyz", port=5432, dbname="lmfdb", user="lmfdb", password="lmfdb", connect_timeout=20)
LIMIT = 500000          # the LMFDB holds every curve up to this conductor
OFFLINE = bool(os.environ.get("ROUTE_OFFLINE"))
_cache = None
_con = [None, False]    # connection, tried


def _load():
    global _cache
    if _cache is None:
        _cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    return _cache


def save():
    if _cache is not None:
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        json.dump(_cache, open(CACHE, "w"), indent=0, sort_keys=True)


def _ask(N):
    if _con[0] is None and not _con[1]:
        _con[1] = True
        try:
            import psycopg2
            _con[0] = psycopg2.connect(**MIRROR)
        except Exception:
            _con[0] = None
    if _con[0] is None:
        return None
    try:
        cur = _con[0].cursor()
        cur.execute("SELECT lmfdb_label, lmfdb_iso, ainvs, cm, torsion FROM ec_curvedata WHERE conductor = %s", (N,))
        return cur.fetchall()
    except Exception:
        _con[0] = None
        return None


def curve(ainvs, N):
    """{'label': ..., 'L-function': isogeny class, 'cm': ..., 'torsion': ...} for the curve with these coefficients"""
    cache = _load()
    key = ",".join(map(str, ainvs))
    if key in cache:
        return dict(cache[key])
    if N > LIMIT:
        out = {"label": None, "L-function": None, "lookup": f"conductor above {LIMIT}, outside the LMFDB"}
    elif OFFLINE:
        return {"label": None, "L-function": None, "lookup": "not looked up"}
    else:
        rows = _ask(N)
        if rows is None:
            return {"label": None, "L-function": None, "lookup": "not looked up"}      # not cached: asked again next time
        out = {"label": None, "L-function": None, "lookup": "not in the LMFDB"}
        for label, iso, a, cm, torsion in rows:
            if ",".join(str(int(v)) for v in a) == key:
                out = {"label": label, "L-function": iso, "cm": int(cm), "torsion": int(torsion)}
    cache[key] = out
    return dict(out)


# ---------------------------------------------------------------- other searches (not cached; use sparingly)
def _query(sql, args):
    """rows of one query on the LMFDB copy, or None when it cannot be reached"""
    if OFFLINE:
        return None
    if _con[0] is None:
        try:
            import psycopg2
            _con[0] = psycopg2.connect(**MIRROR)
        except Exception:
            return None
    try:
        cur = _con[0].cursor()
        cur.execute(sql, args)
        return cur.fetchall()
    except Exception:
        try:
            _con[0].rollback()
        except Exception:
            _con[0] = None
        return None


def newforms(weight, level, max_dim=1):
    """modular forms of this weight and level with trivial character: [{'label', 'dim', 'traces': a_1 .. a_100}]"""
    rows = _query("SELECT label, dim, traces[1:100] FROM mf_newforms WHERE weight = %s AND level = %s "
                  "AND char_order = 1 AND dim <= %s ORDER BY label", (weight, level, max_dim))
    return None if rows is None else [{"label": r[0], "dim": int(r[1]), "traces": [int(x) for x in r[2]]} for r in rows]


def lfunctions(degree, motivic_weight, euler, conductor=None, limit=20):
    """L-functions of the LMFDB with given factors at some primes below 100.

    euler: {prime: [1, c_1, c_2, ...]}, the factor 1 + c_1 T + c_2 T^2 + ... at that prime in the arithmetic
    normalisation (for a curve: [1, -a_p, p]). The numbers at p are the roots of x^d + c_1 x^(d-1) + ... = 0.
    Returns [{'label', 'conductor', 'instances'}]."""
    where, args = ["degree = %s", "motivic_weight = %s"], [degree, motivic_weight]
    if conductor is not None:
        where.append("conductor = %s")
        args.append(conductor)
    for q, coeffs in euler.items():
        where.append(f"euler{int(q)} = %s::numeric[]")
        args.append([int(c) for c in coeffs])
    rows = _query(f"SELECT label, conductor, instance_urls FROM lfunc_search WHERE {' AND '.join(where)} LIMIT %s",
                  args + [limit])
    return None if rows is None else [{"label": r[0], "conductor": int(r[1]), "instances": list(r[2] or [])} for r in rows]


def genus2(conductor):
    """genus-two curves of this conductor: [{'label', 'equation', 'group'}]"""
    rows = _query("SELECT label, eqn, st_group FROM g2c_curves WHERE cond = %s ORDER BY label", (conductor,))
    return None if rows is None else [{"label": r[0], "equation": r[1], "group": r[2]} for r in rows]
