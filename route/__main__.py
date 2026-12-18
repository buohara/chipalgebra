"""python3 -m route build | check | fetch

    build [--no-rcsr] [name ...]   run every system through the six stages and write kb/
    check                          rebuild everything in a scratch folder and report what differs from kb/
    fetch                          download the RCSR files into data/rcsr
"""
import sys

from . import kb, nets

args = sys.argv[1:]
if not args or args[0] not in ("build", "check", "fetch"):
    print(__doc__)
elif args[0] == "fetch":
    nets.fetch_rcsr()
elif args[0] == "check":
    sys.exit(1 if kb.check() else 0)
else:
    names = [a for a in args[1:] if not a.startswith("--")]
    kb.build(rcsr="--no-rcsr" not in args, only=names or None)
