"""Learners for the winder, in the whole-number arithmetic a chip would use.

One cell type does all the learning:

    output  = sum of weight x input over its slots
    update  = each weight moves by (teaching signal x the input it saw a moment ago)

A slot is one weight attached to one input chosen from a pool of candidates. Between spells of
work a keeper does the housekeeping: it recycles slots that are not pulling their weight,
stiffens cells whose surprise has settled, and grows the network where surprise persists.

Number formats
    inputs    8-bit signed, 127 = 1.0
    weights   24-bit signed store; the top 16 bits are what gets multiplied
    error     tension miss in sensor counts, clipped to 10 bits
    output    brake counts, clipped to 12 bits
"""
import math
from collections import deque

import numpy as np

SINE = np.round(127 * np.sin(2 * np.pi * np.arange(4096) / 4096)).astype(np.int64)
HARMONICS = 24
N_ANGLE = 2 * HARMONICS    # a sine and a cosine for each
N_CONTEXT = 6
CREDIT_DELAY = 8           # steps between a brake change and its effect on tension
WEIGHT_MAX = (1 << 23) - 1
_N = np.arange(1, HARMONICS + 1)


def angle_tokens(angle: int) -> np.ndarray:
    """The angle as 48 smooth periodic signals: 1 to 24 cycles per turn."""
    return np.concatenate((SINE[(_N * angle) & 4095], SINE[(_N * angle + 1024) & 4095]))


def context_tokens(speed: float, fill: float) -> np.ndarray:
    """Slow signals: constant, speed, speed squared, and each times how full the coil is."""
    s = round(127 * speed)
    c = round(127 * fill)
    s2 = (s * s) >> 7
    return np.array([127, s, s2, c, (s * c) >> 7, (s2 * c) >> 7], dtype=np.int64)


class Cell:
    """Slots of (input, weight); output is the weighted sum; learning is local."""

    def __init__(self, pool: int, slots: int, shift: int, limit: int, rng=None):
        self.pool = pool
        self.shift = shift
        self.limit = limit
        self.rng = rng
        if slots >= pool:
            self.inputs = np.arange(pool)
        else:
            self.inputs = np.sort(rng.choice(pool, slots, replace=False))
        self.weights = np.zeros(len(self.inputs), dtype=np.int64)
        self.age = np.zeros(len(self.inputs), dtype=np.int64)
        self.use = np.zeros(len(self.inputs), dtype=np.int64)

    @property
    def slots(self) -> int:
        return len(self.inputs)

    def out(self, candidates: np.ndarray) -> int:
        y = int(((self.weights >> 8) * candidates[self.inputs]).sum()) >> 7
        return max(-self.limit, min(self.limit, y))

    def learn(self, teach: int, candidates: np.ndarray, extra_shift: int = 0) -> None:
        s = self.shift + extra_shift
        self.weights += (teach * candidates[self.inputs] + (1 << (s - 1))) >> s    # rounded, so no drift
        np.clip(self.weights, -WEIGHT_MAX, WEIGHT_MAX, out=self.weights)
        self.use += np.abs(self.weights) >> 8

    def renew(self, count: int, min_age: int) -> int:
        """Recycle up to `count` old-enough slots that carry under an eighth of the average load,
        attaching each to a fresh input with weight zero. Returns how many were recycled."""
        self.age += 1
        free = np.setdiff1d(np.arange(self.pool), self.inputs)
        idle = np.flatnonzero((self.age > min_age) & (self.use * 8 < self.use.mean()))
        worst = idle[np.argsort(self.use[idle], kind="stable")][:min(count, len(free))]
        if len(worst):
            self.inputs[worst] = self.rng.choice(free, len(worst), replace=False)
            self.weights[worst] = 0
            self.age[worst] = 0
        self.use[:] = 0
        return len(worst)


class Reflex:
    """The conventional controller: proportional, integral and derivative on the tension miss."""

    def __init__(self, kp: float, ki: float, kd: float, start: float):
        self.kp, self.ki, self.kd = kp, ki, kd
        self.sum = start
        self.prev = 0
        self.rate = 0.0

    def out(self, err: int) -> float:
        self.sum += self.ki * err
        self.rate += 0.3 * ((err - self.prev) - self.rate)
        self.prev = err
        return self.sum + self.kp * err + self.kd * self.rate


class Learner:
    """Reflex plus whatever learns on top of it. Subclasses fill in `extra` and `adapt`."""
    name = "conventional controller"
    multiplies = 0
    weight_bits = 0

    def __init__(self, gains, start: float):
        self.reflex = Reflex(*gains, start)
        self.speed_cmd = 1.0
        self.log = []

    def act(self, err: int, angle: int, speed: float, fill: float) -> int:
        e = max(-511, min(511, err))
        return round(self.reflex.out(err)) + self.extra(e, angle, speed, fill)

    def extra(self, e, angle, speed, fill) -> int:
        return 0

    def housekeep(self, surprise: float, turn: int) -> None:
        pass


class FlatCell(Learner):
    """One large cell that sees every angle signal times every slow signal."""
    name = "one large cell"

    def __init__(self, gains, start, seed=0, shift=10):
        super().__init__(gains, start)
        self.cell = Cell(N_ANGLE * N_CONTEXT + N_CONTEXT, 10**9, shift, 2047)
        self.past = deque(maxlen=CREDIT_DELAY)
        self.multiplies = self.cell.slots + N_ANGLE * N_CONTEXT
        self.weight_bits = 24 * self.cell.slots

    def extra(self, e, angle, speed, fill):
        ctx = context_tokens(speed, fill)
        x = np.concatenate(((np.outer(ctx, angle_tokens(angle)) >> 7).ravel(), ctx))
        if len(self.past) == CREDIT_DELAY:
            self.cell.learn(e, self.past[0])
        self.past.append(x)
        return self.cell.out(x)


class Tree(Learner):
    """Pattern cells over angle, each scaled by a gain that a context cell sets from slow signals.

        brake = reflex + sum over pattern cells of gain_j(slow signals) x pattern_j(angle)

    With `grown`, it starts as one pattern cell at gentle speed and the keeper unlocks speed
    and adds cells. Without, everything is switched on at full speed from the first step.
    """
    SPEEDS = (0.25, 0.5, 1.0)
    SAFE = 2.0           # percent mean tension miss below which more speed may be unlocked
    CHECKS = 2           # checks without a 10% improvement before surprise counts as stuck
    MAX_STIFF = 2
    RENEW = 4            # slots a cell may recycle per check

    def __init__(self, gains, start, seed=0, patterns=2, slots=16, grown=False, renewal=True,
                 shift=6, gain_shift=6):
        super().__init__(gains, start)
        self.rng = np.random.default_rng(seed)
        self.name = "tree, grown" if grown else "tree, all on at once"
        if not renewal:
            self.name += ", no renewal"
        self.grown, self.renewal = grown, renewal
        self.slots, self.shift, self.gain_shift = slots, shift, gain_shift
        self.max_patterns = patterns
        self.patterns, self.gains = [], []
        self.context_on = not grown
        self.stage = 0 if grown else len(self.SPEEDS) - 1
        self.speed_cmd = self.SPEEDS[self.stage]
        self.stiff = 0
        self.stuck = 0
        self.floor = 0.0
        self.best = float("inf")
        self.past = deque(maxlen=CREDIT_DELAY)
        for _ in range(1 if grown else patterns):
            self.add_pattern()

    def add_pattern(self) -> None:
        self.patterns.append(Cell(N_ANGLE, self.slots, self.shift, 2047, self.rng))
        g = Cell(N_CONTEXT, N_CONTEXT, self.gain_shift, 255)
        if len(self.gains) == 0:
            g.weights[0] = 64 << 8                                    # gain 1.0 on the constant
        else:
            g.weights[:] = self.rng.integers(-16, 17, N_CONTEXT) << 8  # small, to break the tie
        self.gains.append(g)

    @property
    def multiplies(self):
        return sum(p.slots + 1 for p in self.patterns) + (N_CONTEXT * len(self.gains) if self.context_on else 0)

    @property
    def weight_bits(self):
        return 24 * (sum(p.slots for p in self.patterns) + (N_CONTEXT * len(self.gains) if self.context_on else 0))

    def extra(self, e, angle, speed, fill):
        x = angle_tokens(angle)
        ctx = context_tokens(speed, fill)
        ys = [p.out(x) for p in self.patterns]
        gs = [g.out(ctx) for g in self.gains]
        if len(self.past) == CREDIT_DELAY:
            px, pctx, pys, pgs = self.past[0]
            for p, g, y, gain in zip(self.patterns, self.gains, pys, pgs):
                p.learn((e * gain) >> 6, px, self.stiff)
                if self.context_on:
                    g.learn((e * y) >> 8, pctx, self.stiff)
        self.past.append((x, ctx, ys, gs))
        return sum((g * y) >> 6 for g, y in zip(gs, ys))

    def housekeep(self, surprise, turn):
        """Called every few turns with the mean tension miss (percent of target) since last time.

        Surprise that has stopped falling is the cue to change something: unlock more speed if
        the work is within tolerance, else grow, else stiffen. A jump in surprise loosens again.
        """
        note = None
        if self.stiff and surprise > 2 * self.floor:
            self.stiff = 0
            note = "loosen"
        if surprise < 0.9 * self.best:
            self.best = surprise
            self.stuck = 0
        else:
            self.stuck += 1
        if self.stuck >= self.CHECKS and not note:
            if self.stage < len(self.SPEEDS) - 1:
                if surprise < self.SAFE:
                    self.stage += 1
                    self.speed_cmd = self.SPEEDS[self.stage]
                    note = f"unlock speed {self.speed_cmd}"
            elif not self.context_on:
                self.context_on = True
                note = "grow: context cell"
            elif len(self.patterns) < self.max_patterns:
                self.add_pattern()
                note = "grow: pattern cell"
            elif self.stiff < self.MAX_STIFF:
                self.stiff += 1
                self.floor = surprise
                note = f"stiffen to {self.stiff}"
        if note:
            self.best = float("inf")
            self.stuck = 0
        if self.renewal:
            for p in self.patterns:
                p.renew(self.RENEW, min_age=1)
        if note:
            self.log.append((turn, note))


class BitPattern(Learner):
    """Long random bit strings stand for (angle, coil fill, speed); memory is one counter per bit.

    Pairing is bitwise XOR (here: product of +-1). The output is the sum of the counters, each
    added or subtracted according to its bit. Learning adds or subtracts the miss the same way.
    There is no multiplier anywhere.
    """
    name = "bit-pattern cell"
    ANGLES, FILLS, SPEEDS = 64, 8, 3
    MEMORY_MAX = (1 << 19) - 1

    def __init__(self, gains, start, seed=0, bits=512, rate=3):
        super().__init__(gains, start)
        rng = np.random.default_rng(seed)
        self.bits = bits
        self.out_shift = rate + int(math.log2(bits)) - 8
        self.angle_code = self._levels(rng, self.ANGLES, 32, bits, wrap=True)
        self.fill_code = self._levels(rng, self.FILLS, 3, bits, wrap=False)
        self.speed_code = rng.choice((-1, 1), (self.SPEEDS, bits))
        self.memory = np.zeros(bits, dtype=np.int64)
        self.past = deque(maxlen=CREDIT_DELAY)
        self.adds = 2 * bits
        self.weight_bits = 20 * bits

    @staticmethod
    def _levels(rng, levels, anchors, bits, wrap):
        """Codes in which neighbouring levels share most bits and distant ones share half.

        Random anchor strings are spaced along the range; a level between two anchors takes
        each bit from one or the other, more from the nearer.
        """
        anchor = rng.choice((-1, 1), (anchors + (0 if wrap else 1), bits))
        cut = rng.random(bits)
        codes = np.empty((levels, bits), dtype=np.int64)
        for i in range(levels):
            x = i * anchors / (levels if wrap else levels - 1)
            k = min(int(x), anchors - 1) if not wrap else int(x)
            codes[i] = np.where(cut < x - k, anchor[(k + 1) % len(anchor)], anchor[k % len(anchor)])
        return codes

    def extra(self, e, angle, speed, fill):
        s = min(self.SPEEDS - 1, int(speed * self.SPEEDS))
        f = min(self.FILLS - 1, int(fill * self.FILLS))
        h = self.angle_code[angle * self.ANGLES >> 12] * self.fill_code[f] * self.speed_code[s]
        if len(self.past) == CREDIT_DELAY:
            self.memory += e * self.past[0]
            np.clip(self.memory, -self.MEMORY_MAX, self.MEMORY_MAX, out=self.memory)
        self.past.append(h)
        y = int(((self.memory >> 8) * h).sum()) >> self.out_shift
        return max(-2047, min(2047, y))
