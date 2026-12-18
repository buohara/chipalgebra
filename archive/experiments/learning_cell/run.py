"""Compare learners on the winder.

Run:  python3 experiments/learning_cell/run.py            # table, results.json
      python3 experiments/learning_cell/run.py --plot     # also the figure (needs matplotlib)
      python3 experiments/learning_cell/run.py --tune     # re-derive the conventional gains
"""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from cells import BitPattern, FlatCell, Learner, Tree  # noqa: E402
from plant import BRAKE_FULL_SCALE, COUNTS, WIRE_A, WIRE_B, Winder  # noqa: E402

COIL_TURNS = 20
COILS = 30
SWITCH_COIL = 18          # wire B from this coil on
CHECK_TURNS = 4           # housekeeping interval
TOLERANCE = 3.0           # percent; a turn worse than this is out of tolerance
RECOVERED = 1.0           # percent; recovered once three turns in a row are under this
AVERAGED = ("recovery_turns", "bad_turns")
GAINS_A = (4.0, 0.005, 48.0)   # conventional controller tuned on wire A; see --tune
GAINS_B = (2.0, 0.005, 24.0)   # the same, retuned by hand for wire B
REFLEX = (1.0, 0.02, 12.0)     # the mild reflex under every learning cell; stable on both wires


def simulate(make, coils=COILS, switch_coil=SWITCH_COIL, wire=WIRE_A, seed=0):
    """Wind `coils` coils. Returns the learner and one record per turn."""
    plant = Winder(wire, seed)
    learner = make(plant.brake / BRAKE_FULL_SCALE * COUNTS)
    turns, sq, peak, steps, miss, checks = [], 0.0, 0.0, 0, 0, 0
    total = coils * COIL_TURNS
    switched = False
    coil_start = 0
    while len(turns) < total:
        turn = len(turns)
        if not switched and turn >= switch_coil * COIL_TURNS:
            plant.set_wire(WIRE_B)
            switched = True
        if turn % COIL_TURNS == 0 and turn != coil_start:
            coil_start = turn
            plant.fill = 0.0
            plant.set_wire(plant.wire)      # new coil: wire re-threaded at its target tension
        plant.fill = (plant.turns % COIL_TURNS) / COIL_TURNS
        tension, angle = plant.sense()
        err = plant.wire.target_counts - tension
        plant.step(learner.act(err, angle, plant.speed, plant.fill), learner.speed_cmd)
        rel = (plant.tension - plant.wire.target) / plant.wire.target
        sq += rel * rel
        peak = max(peak, abs(rel))
        miss += abs(err)
        steps += 1
        checks += 1
        if plant.turns >= turn + 1:
            turns.append({"rms": 100 * math.sqrt(sq / steps), "peak": 100 * peak,
                          "speed": plant.speed, "steps": steps})
            sq, peak, steps = 0.0, 0.0, 0
            if len(turns) % CHECK_TURNS == 0:
                learner.housekeep(100 * miss / checks / plant.wire.target_counts, len(turns))
                miss, checks = 0, 0
    return learner, turns


def summarize(learner, turns):
    s = SWITCH_COIL * COIL_TURNS
    mean = lambda rows: sum(r["rms"] for r in rows) / len(rows)
    recover = next((i for i in range(s, len(turns) - 2)
                    if all(t["rms"] < RECOVERED for t in turns[i:i + 3])), len(turns))
    return {
        "name": learner.name,
        "first_coil": mean(turns[:COIL_TURNS]),
        "error_before": mean(turns[s - 3 * COIL_TURNS:s]),
        "error_after": mean(turns[-3 * COIL_TURNS:]),
        "recovery_turns": recover - s,
        "bad_turns": sum(t["rms"] > TOLERANCE for t in turns),
        "worst_peak": max(t["peak"] for t in turns),
        "seconds": sum(t["steps"] for t in turns) / 1000,
        "multiplies": learner.multiplies,
        "adds": getattr(learner, "adds", 0),
        "weight_bits": learner.weight_bits,
        "log": learner.log,
    }


def learners(seed, gains=REFLEX):
    return [
        lambda u: Learner(GAINS_A, u),
        lambda u: FlatCell(gains, u),
        lambda u: Tree(gains, u, seed),
        lambda u: Tree(gains, u, seed, renewal=False),
        lambda u: Tree(gains, u, seed, grown=True),
        lambda u: BitPattern(gains, u, seed),
    ]


def tune(wire):
    """Grid search for the conventional gains at full speed on one wire."""
    grid = itertools.product((0.5, 1, 2, 4, 8), (0.005, 0.02, 0.1), (0, 6, 12, 24, 48))
    best = None
    for g in grid:
        _, turns = simulate(lambda u: Learner(g, u), coils=1, switch_coil=99, wire=wire)
        score = sum(t["rms"] for t in turns[4:]) / len(turns[4:])
        if best is None or score < best[0]:
            best = (score, g)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--tune", action="store_true")
    ap.add_argument("--seeds", type=int, default=3)
    args = ap.parse_args()
    if args.tune:
        print("wire A:", tune(WIRE_A))
        print("wire B:", tune(WIRE_B))
        return

    runs = []                       # runs[seed][learner] = (summary, per-coil error)
    for seed in range(args.seeds):
        runs.append([])
        for make in learners(seed):
            learner, turns = simulate(make, seed=seed)
            coil = [sum(t["rms"] for t in turns[i:i + COIL_TURNS]) / COIL_TURNS
                    for i in range(0, len(turns), COIL_TURNS)]
            runs[-1].append((summarize(learner, turns), coil))
    rows, traces = [], {}
    for per_seed in zip(*runs):
        first = per_seed[0][0]
        row = {k: (sum(s[k] for s, _ in per_seed) / len(per_seed) if isinstance(v, float) or k in AVERAGED else v)
               for k, v in first.items()}
        row["error_after_range"] = [min(s["error_after"] for s, _ in per_seed),
                                    max(s["error_after"] for s, _ in per_seed)]
        rows.append(row)
        traces[first["name"]] = [round(sum(c[i] for _, c in per_seed) / len(per_seed), 3)
                                 for i in range(COILS)]
    _, turns = simulate(lambda u: Learner(GAINS_B, u), coils=4, switch_coil=0)
    retuned = sum(t["rms"] for t in turns[COIL_TURNS:]) / (3 * COIL_TURNS)

    print(f"mean of {args.seeds} runs; errors are RMS tension error, percent of target")
    print(f"{'learner':<34}{'coil 1':>7}{'wire A':>7}{'wire B':>7}{'recover':>8}{'bad':>6}"
          f"{'peak':>6}{'secs':>6}{'mult':>6}{'adds':>6}{'bits':>7}")
    for r in rows:
        print(f"{r['name']:<34}{r['first_coil']:>7.2f}{r['error_before']:>7.2f}{r['error_after']:>7.2f}"
              f"{r['recovery_turns']:>8.0f}{r['bad_turns']:>6.0f}{r['worst_peak']:>6.0f}"
              f"{r['seconds']:>6.0f}{r['multiplies']:>6}{r['adds']:>6}{r['weight_bits']:>7}")
    print(f"conventional controller retuned by hand for wire B: {retuned:.2f} %")
    for r in rows:
        for turn, note in r["log"]:
            print(f"  {r['name']} (first run): turn {turn}: {note}")

    out = {"rows": rows, "retuned_for_wire_b": retuned, "traces": traces,
           "switch_coil": SWITCH_COIL, "coil_turns": COIL_TURNS, "seeds": args.seeds}
    (HERE / "results.json").write_text(json.dumps(out, indent=1))
    if args.plot:
        from plot import plot
        plot(out, HERE / "results.png")


if __name__ == "__main__":
    main()
