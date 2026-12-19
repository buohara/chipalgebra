# Counting techniques

Plain enumeration of n step factors over a field of q = p^k elements costs q^n evaluations. In 4D that is 10^8 at
p = 101 and 10^16 over the field of p^2 elements. The techniques below avoid it. Each one is checked in this
repository, and [route/count.py](../route/count.py) holds the code. This page belongs to the knowledge base so that
every agent starts from the same set of techniques.

| Technique | When it applies | Cost | Where |
|---|---|---|---|
| Transform over values | The equation is a sum of independent pieces, for example u1 + u2 + u3 + u4 = M. One Fourier transform gives the count for every M at once. | q log q | `count.convolve` |
| Transform over powers of a generator | The equation is a product of independent pieces, for example u1 u2 u3 = t. The nonzero elements are powers of one generator, so a product is a sum of exponents. | q log q | `count.convolve_product` |
| Work in u = X + 1/X | The equation contains X only through X + 1/X. Sum over u with the weight c(u), the number of X with that u. | halves the work per step factor | `Field.c` |
| Joint distributions | The equation depends on a few combinations, for example s = u1 + u2 + u3 and r = u1^2 + u2^2 + u3^2. Build the distribution of the pair (s, r) by transforms, then sum over it. | q^2 instead of q^3 | `count.convolve` on a product of two fields, or a direct double loop |
| Solve for the last variable | The equation is linear or quadratic in one variable. Sum over the others and count the roots with the square test. | q^(n-1) | `Field.chi`, `Field.sqrt` |
| Mirror symmetry of the numbers | The d numbers at a prime come in pairs x and p^w / x. Counts over p, ..., p^(d/2) fix all d numbers, and one further count tests them. | half the field extensions | `count.numbers_at_prime` |
| Fibre tables | Fixing some step factors leaves a known family of genus-one curves. PARI gives a_p(t) for every t without enumeration, and the count is a sum over the table. | p calls of `ellap` | `count.ap_table` |
| Symmetry | The equation has mirror or rotation symmetries. The count splits into pieces of lower degree, one for each symmetry type. Identify each piece separately. | smaller equations | by hand, per system |
| Curves y^2 = f(x) | A piece is a curve of this form of any genus. PARI gives its whole equation at p. | polynomial in log p | `pari.hyperellcharpoly` |
| Predict the conductor | By the conductor part of the conjecture, the bad primes are those where the parameter meets a special value. | none | `family.meeting_primes` |
| Identify from few primes | With the conductor predicted, the numbers at three or four small primes pin the L-function in the LMFDB. | one query | `identify.lfunctions`, `identify.newforms`, `identify.genus2`, `identify.curve` |
| Stop counting after identification | Once the L-function has a label, all further numbers come from the LMFDB or from PARI. | none | `identify`, PARI `ellap`, `mfcoefs` |
| Functional equation | A numerical check of the functional equation fixes the conductor and the factors at bad primes. | seconds to minutes | PARI `lfuncreate`, `lfuncheckfeq` |
| Exact transform modulo primes | The sums pass extended precision: a piece of n numbers needs sums of size n q^((n+1)/2), which is above 10^19 for 7 directions once q passes 10^5. The transform over the field is taken modulo primes l = 1 mod p, where a p-th root of 1 exists, and each count is rebuilt from four remainders. Checked: equal to the direct count in 24 of 24 cases and to extended-precision lists in 15 of 15. | k p q for each prime l; 19^7 = 893,871,739 elements in 4 minutes on 8 cores | `experiments/mesh_lfunction/seven_directions.py` |
| Closed walks | The count modulo p equals a sum over closed walks shorter than p. It is a cheap check of signs and normalisation. | p^2 | `paths_mod_p.py` |
| Sum over a shared variable | The equation reads f(one group of step factors) = g(s), and s is shared with the other group. The count is a sum over s of the two groups' counts. | q for each field | `mining/qed-electron/flux_count.py` |

## Rules

1. Estimate the cost before a run. Vectorised numpy does about 10^8 simple operations per second. A run above
   10^10 operations needs a better technique, not more time.
2. Check a fast route against `count.torus_count` at one or two small primes before trusting it.
3. A set of numbers at a prime is accepted only when its equation has whole coefficients, its roots have the
   size p^(w/2), and it reproduces one count that was not used to find it. `count.numbers_at_prime` reports that
   last test as `checks`, and `checks` is `None` when no further count was given. A wrong degree passes the first
   two tests more often than not.
4. Keep arrays under 2 GB and single runs under 10 minutes. Several agents share one machine with 8 cores.
5. Queries to the LMFDB copy are few and specific. A search by Euler factors without a conductor scans the
   whole table and takes about 20 seconds.

## A worked case

The free field on the 4D mesh at mass M has the equation u1 + u2 + u3 + u4 = M.

```python
from route import count
p = 31
sums = []
for k in (1, 2, 3):                                # fields of p, p^2 and p^3 elements
    F = count.Field(p, k); q = F.q
    N4 = count.convolve(F, [F.c] * 4)              # the count for every M
    N2 = count.convolve(F, [F.c] * 2)
    a2 = q - 3 - int(N2[9])                        # the 2D curve u + v = 9
    sums.append(q**3 - 4*q**2 + 4*q - 7 - 3*q*a2 - int(N4[9]))
print(count.numbers_at_prime(sums, degree=4, weight=3, p=p))
```

This prints the equation of the four numbers at p = 31 in about a second:
x^4 + 232 x^3 + 35774 x^2 + 6911512 x + 31^6 = 0, with all four roots of size 31^(3/2). The counts over p and p^2
fix the equation, and the count over p^3 confirms it (`tested` 1, `checks` True). With degree 6 the same three
counts also give whole coefficients and roots of the right size, and nothing is left to test them with. That is
why the further count is required.

## Not built yet

The period-series method computes the numbers at p for every value of a parameter from the differential
equation of the family, in time proportional to p. It would replace counting for one-parameter families in 4D
and 5D. It is a candidate task.

## Techniques from the mining agents (18 December 2026)

Each of these was checked by the agent that found it, with the example shown. The first is now in
`route/count.py`. The others are in the agents' folders and have not been moved yet.

| Technique | Checked example | Where |
|---|---|---|
| Product equations by a transform over the powers of a generator | body-centred cubic net, u1 u2 u3 = t: equal to plain enumeration at p = 5 to 13 | `count.convolve_product` |
| Sum over a shared variable, for an equation f(flux plane) = g(s) | half flux in 4D: equal to plain counts in 46 of 46 cases at p = 5, 7; a field of 13^7 elements in 100 s | `mining/qed-electron/flux_count.py` |
| The degree before any fit: 2S - 8, with S the number of values of s (infinity included) where a genus-one fibre degenerates | 12 and 10 predicted for magnetic and electric half flux, then found | `mining/qed-electron/FINDINGS.md` |
| Fit of the split N = q^2 + A q + b + (numbers): b is fixed modulo p by the counts over p and p^2, then A by divisibility | three cubic nets; the constant can depend on the square test of -1 | `mining/crystals-3d/per_prime.py` |
| Traces of a whole family by one transform: y^2 = x (x + 16)(x + W) for every W | W = t^2 gives the square net at t | `mining/strong-su3/su3lib.py` |
| A quadric with a linear last variable: one transform of length q for each second variable gives every M | SU(2) background: p = 3000 in 0.5 s, equal to plain enumeration in 12 of 12 cases | `mining/su2-background/su2count.py` |
| Counts twisted by a permutation of the step factors give the part of one representation of the symmetry group | SU(2) background: whole numbers at 25 primes | `mining/su2-background/symmetry.py` |
| A curve over a number field in place of counting, once the family is recognised | simple and face-centred cubic nets: 2894 of 2894 cases | `mining/crystals-3d/per_prime.py` |
| Adding a direction: B5(M) = -2 - q B3(M) - sum over the fifth step of B4(M - u5), with B_n the sum of the n new numbers | 20050 of 20050 cases | `mining/cga-5d/mass_step.py` |
| The value at the centre by a sum with Bessel functions, for sign + | 4D free field: 27 digits from 345000 coefficients | `mining/electroweak-vacuum/central.py` |

Warnings from the same work:

- `count.euler_factor` cannot test itself when it is given exactly half the sums. Degrees 10, 8 and 6 all passed
  its size test at p = 11 for one piece. `count.numbers_at_prime` replaces it.
- One of the numbers can be a plain power of p with a sign. It then hides among the terms in q and the count does
  not show it. On the cubic nets one of the three numbers is of this kind.
- `Field` keeps tables for every element. About 5 x 10^6 elements is its practical limit, and p = 2 is not
  supported.
- PARI's `ellminimaltwist` returns the twist of least conductor only with the flag 1.
- A script named `numbers.py` hides a module of the Python library and stops every import.

## Adding a technique

An agent that finds a new technique, or finds that one of these fails for its model, records it under "Tricks" in
its `FINDINGS.md` with one checked example and the measured saving. After review the technique is added to the
table above, and its code moves into `route/count.py`.
