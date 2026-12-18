# Counting techniques

Plain enumeration of n step factors over a field of q = p^k elements costs q^n evaluations. In 4D that is 10^8 at
p = 101 and 10^16 over the field of p^2 elements. The techniques below avoid it. Each one is checked in this
repository, and [route/count.py](../route/count.py) holds the code. This page belongs to the knowledge base so that
every agent starts from the same set of techniques.

| Technique | When it applies | Cost | Where |
|---|---|---|---|
| Transform over values | The equation is a sum of independent pieces, for example u1 + u2 + u3 + u4 = M. One Fourier transform gives the count for every M at once. | q log q | `count.convolve` |
| Work in u = X + 1/X | The equation contains X only through X + 1/X. Sum over u with the weight c(u), the number of X with that u. | halves the work per step factor | `Field.c` |
| Joint distributions | The equation depends on a few combinations, for example s = u1 + u2 + u3 and r = u1^2 + u2^2 + u3^2. Build the distribution of the pair (s, r) by transforms, then sum over it. | q^2 instead of q^3 | `count.convolve` on a product of two fields, or a direct double loop |
| Solve for the last variable | The equation is linear or quadratic in one variable. Sum over the others and count the roots with the square test. | q^(n-1) | `Field.chi`, `Field.sqrt` |
| Mirror symmetry of the numbers | The d numbers at a prime come in pairs x and p^w / x. Counts over p, ..., p^(d/2) fix all d numbers. | half the field extensions | `count.euler_factor` |
| Fibre tables | Fixing some step factors leaves a known family of genus-one curves. PARI gives a_p(t) for every t without enumeration, and the count is a sum over the table. | p calls of `ellap` | `count.ap_table` |
| Symmetry | The equation has mirror or rotation symmetries. The count splits into pieces of lower degree, one for each symmetry type. Identify each piece separately. | smaller equations | by hand, per system |
| Curves y^2 = f(x) | A piece is a curve of this form of any genus. PARI gives its whole equation at p. | polynomial in log p | `pari.hyperellcharpoly` |
| Predict the conductor | By the conductor part of the conjecture, the bad primes are those where the parameter meets a special value. | none | `family.meeting_primes` |
| Identify from few primes | With the conductor predicted, the numbers at three or four small primes pin the L-function in the LMFDB. | one query | `identify.lfunctions`, `identify.newforms`, `identify.genus2`, `identify.curve` |
| Stop counting after identification | Once the L-function has a label, all further numbers come from the LMFDB or from PARI. | none | `identify`, PARI `ellap`, `mfcoefs` |
| Functional equation | A numerical check of the functional equation fixes the conductor and the factors at bad primes. | seconds to minutes | PARI `lfuncreate`, `lfuncheckfeq` |
| Closed walks | The count modulo p equals a sum over closed walks shorter than p. It is a cheap check of signs and normalisation. | p^2 | `paths_mod_p.py` |

## Rules

1. Estimate the cost before a run. Vectorised numpy does about 10^8 simple operations per second. A run above
   10^10 operations needs a better technique, not more time.
2. Check a fast route against `count.torus_count` at one or two small primes before trusting it.
3. A set of numbers at a prime is accepted only when its equation has whole coefficients, its roots have the
   size p^(w/2), and it reproduces one count that was not used to find it.
4. Keep arrays under 2 GB and single runs under 10 minutes. Several agents share one machine with 8 cores.
5. Queries to the LMFDB copy are few and specific. A search by Euler factors without a conductor scans the
   whole table and takes about 20 seconds.

## A worked case

The free field on the 4D mesh at mass M has the equation u1 + u2 + u3 + u4 = M.

```python
from route import count
p = 101
sums = []
for k in (1, 2):                                   # fields of p and p^2 elements
    F = count.Field(p, k); q = F.q
    N4 = count.convolve(F, [F.c] * 4)              # the count for every M
    N2 = count.convolve(F, [F.c] * 2)
    a2 = q - 3 - int(N2[9])                        # the 2D curve u + v = 9
    sums.append(q**3 - 4*q**2 + 4*q - 7 - 3*q*a2 - int(N4[9]))
print(count.euler_factor(sums, degree=4, weight=3, p=p))
```

This prints the equation of the four numbers at p = 101 in a fraction of a second:
x^4 + 388 x^3 - 93122 x^2 + 399756788 x + 101^6 = 0, with all four roots of size 101^(3/2).

## Not built yet

The period-series method computes the numbers at p for every value of a parameter from the differential
equation of the family, in time proportional to p. It would replace counting for one-parameter families in 4D
and 5D. It is a candidate task.

## Adding a technique

An agent that finds a new technique, or finds that one of these fails for its model, records it under "Tricks" in
its `FINDINGS.md` with one checked example and the measured saving. After review the technique is added to the
table above, and its code moves into `route/count.py`.
