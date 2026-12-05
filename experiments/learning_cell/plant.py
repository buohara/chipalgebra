"""A coil winder: the thing the learning cell has to control.

    feed spool --> wire (a spring) --> coil on a square former, turned at a set speed
        ^                |                    |
      brake        tension sensor        angle sensor

The former is square, so it takes up wire unevenly: four tugs per turn. The spool has inertia
and cannot follow the tugs on its own, so tension ripples unless the brake eases and tightens
in step. The coil thickens as it fills, which scales the ripple. A wire change alters the
spring, the spool and the target tension.

The controller sees and sets whole numbers only, as a chip would:

    tension   12 bits over 0..20 N
    angle     12 bits per turn
    brake     12 bits over 0..0.8 N m
"""
import math
import random
from dataclasses import dataclass

DT = 1e-3            # control step, seconds
SUBSTEPS = 4
FULL_SPEED = 2.5     # turns per second at speed 1.0
TENSION_FULL_SCALE = 20.0
BRAKE_FULL_SCALE = 0.8
COUNTS = 4096
SPOOL_RADIUS = 0.05
FORMER_HALF_DIAGONAL = 0.05
COIL_GROWTH = 0.2    # the coil is this much larger when full
BRAKE_LAG = 5e-3     # seconds; the brake does not respond instantly
SPEED_SLEW = 1.0     # speed units per second
VISCOUS = 1e-3       # N m s
WIRE_DAMPING = 8.0   # N s / m
NOISE = 0.03         # N, tension sensor


@dataclass(frozen=True)
class Wire:
    """One wire and its spool."""
    stiffness: float   # N / m
    inertia: float     # kg m^2, spool
    target: float      # N, tension to hold

    @property
    def target_counts(self) -> int:
        return round(self.target / TENSION_FULL_SCALE * COUNTS)


WIRE_A = Wire(stiffness=2000.0, inertia=2e-4, target=5.0)
WIRE_B = Wire(stiffness=4000.0, inertia=3e-4, target=8.0)


def takeup_radius(theta: float, fill: float) -> float:
    """Lever arm of the wire on a square former at angle theta, coil filled 0..1."""
    phi = (theta + math.pi / 4) % (math.pi / 2) - math.pi / 4
    return FORMER_HALF_DIAGONAL * (1 + COIL_GROWTH * fill) * math.cos(phi)


class Winder:
    def __init__(self, wire: Wire, seed: int = 0):
        self.rng = random.Random(seed)
        self.theta = 0.0
        self.speed = 0.0
        self.brake = 0.0
        self.fill = 0.0
        self.set_wire(wire)

    def set_wire(self, wire: Wire) -> None:
        """Thread a wire and bring it to its target tension at rest."""
        self.wire = wire
        self.stretch = wire.target / wire.stiffness
        self.spool_speed = self.speed * FULL_SPEED * 2 * math.pi * takeup_radius(self.theta, self.fill) / SPOOL_RADIUS
        self.brake = max(0.0, wire.target * SPOOL_RADIUS - VISCOUS * self.spool_speed)
        self.tension = wire.target

    @property
    def turns(self) -> float:
        return self.theta / (2 * math.pi)

    def sense(self) -> tuple[int, int]:
        """(tension, angle) as the chip reads them."""
        t = self.tension + self.rng.gauss(0.0, NOISE)
        t = min(COUNTS - 1, max(0, round(t / TENSION_FULL_SCALE * COUNTS)))
        a = int(self.theta / (2 * math.pi) * COUNTS) % COUNTS
        return t, a

    def step(self, brake_counts: int, speed_cmd: float) -> None:
        """Advance one control step with the given brake setting and winder speed (0..1)."""
        w = self.wire
        cmd = min(COUNTS - 1, max(0, brake_counts)) * BRAKE_FULL_SCALE / COUNTS
        h = DT / SUBSTEPS
        slew = SPEED_SLEW * DT
        self.speed += min(slew, max(-slew, speed_cmd - self.speed))
        omega = self.speed * FULL_SPEED * 2 * math.pi
        for _ in range(SUBSTEPS):
            self.brake += (cmd - self.brake) * h / BRAKE_LAG
            takeup = omega * takeup_radius(self.theta, self.fill)
            rate = takeup - self.spool_speed * SPOOL_RADIUS
            self.tension = max(0.0, w.stiffness * self.stretch + WIRE_DAMPING * rate)
            # A brake only resists: it cannot turn the spool backwards.
            torque = self.tension * SPOOL_RADIUS - VISCOUS * self.spool_speed
            torque -= self.brake if self.spool_speed > 0 or torque > self.brake else torque
            self.spool_speed = max(0.0, self.spool_speed + torque / w.inertia * h)
            self.stretch += (takeup - self.spool_speed * SPOOL_RADIUS) * h
            self.theta += omega * h


def ideal_brake(wire: Wire, theta: float, fill: float, speed: float) -> float:
    """Brake torque (N m) that holds tension exactly at steady winder speed. For tests."""
    omega = speed * FULL_SPEED * 2 * math.pi
    d = FORMER_HALF_DIAGONAL * (1 + COIL_GROWTH * fill)
    phi = (theta + math.pi / 4) % (math.pi / 2) - math.pi / 4
    spool_speed = omega * d * math.cos(phi) / SPOOL_RADIUS
    spool_accel = -omega * omega * d * math.sin(phi) / SPOOL_RADIUS
    return wire.target * SPOOL_RADIUS - VISCOUS * spool_speed - wire.inertia * spool_accel
