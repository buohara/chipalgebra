# Counting with a gauge field

Track 3 of [STATUS.md](STATUS.md). Working notes, 12 December 2026.

## The pieces

| Piece | GA | Cells |
|---|---|---|
| electron ψ | even multivector | vertices, faces, 4-volumes |
| gauge field A | vector; one rotor R per edge | edges |
| F | bivector; turn around a face | faces |

Equations: ∇ψ = mψT, with each step across an edge turned by R; ∇·F = J.

## Gauge freedom

Turn the frame at one vertex: ψ there and the rotors on its edges change, and every equation still holds.

What survives is the turn around a face:

```
   b ───R2──▶ c
   ▲          │
   R1         R3        F = R1·R2·R3·R4
   │          ▼
   a ◀──R4─── d
```

A frame change at a corner enters once and leaves once, so it cancels.

## What to count

| Count | Size |
|---|---|
| field values on every cell | p^(cells): explodes |
| step factors yᵢ (free field) | p⁴ |
| step factors yᵢ + face rotors w (gauge field) | p^(4 + a few) |

Free case: count step factors, not cell values. Gauge case: the same, with face rotors.

| Factor | Meaning | Continuous | Modulo p |
|---|---|---|---|
| y | change of ψ along one edge | e^(k) | a number y |
| w | turn of ψ around one face | rotor e^(Iσ₃θ) = cos θ + Iσ₃ sin θ | rotor w = a + b Iσ₃, a² + b² = 1 (mod p) |

## Rotors modulo p

w = a + b Iσ₃ with a, b in 0…p−1 and a² + b² = 1 (mod p). Since (Iσ₃)² = −1, this is a pure turn.

Order of w: the smallest N with w^N = 1.

Modulo 7, w = 2 + 2Iσ₃:

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| w^k | 2+2Iσ₃ | Iσ₃ | 5+2Iσ₃ | **−1** | 5+5Iσ₃ | 6Iσ₃ | 2+5Iσ₃ | **1** |

Order 8: an eighth of a full turn. w² = Iσ₃ is a quarter turn; w⁴ = −1 a half turn.

| p | rotors modulo p |
|---|---|
| remainder 3 on division by 4 (7, 11, …) | p + 1 |
| remainder 1 on division by 4 (5, 13, …) | p − 1 (here −1 has a square root, and Iσ₃ can be replaced by a number) |

## Choosing p

| Choice | Effect |
|---|---|
| p | every step factor satisfies y^(p−1) = 1 (Fermat): the mesh is a ring of p − 1 vertices in each direction |
| N dividing p + 1 or p − 1 (the number of rotors) | a rotor of order N exists modulo p: the mesh can hold a face turn of 1/N of a circle |

The prime fixes both the mesh and the turns it can hold.

## Open

- The equation in (yᵢ, w) for a uniform field.
- Turns that vary from face to face (one photon wave, then general).
