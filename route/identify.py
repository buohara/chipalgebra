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
