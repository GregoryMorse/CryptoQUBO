# Compact p=23 product-leaf frontier

## Best verified usable formula

The production catalog already contains an aux-free, information-minimum
5+5 formula for `x*y = 1 (mod 23)`:

```text
L = (1,2,4,6,10)
R = (1,2,4,8,8)
variables = 10
auxiliary variables = 0
max|Q| = 4
```

This is currently the best usable compact result.  The complete coefficients
and 22 zero minterms are in `sat_qubo/data/qubo_mod_n_eq_k.json`.

An exact complete-table bounded-integer solve proves that this particular
radix pair has no max-|Q|<=3 formula.  Its max-|Q|=4 certificate is therefore
coefficient-optimal for the fixed codebooks (this is not a lower bound over
all other 5+5 radix pairs).  The new fixed-radix forest-Benders model also
closed the max-|Q|<=2 case independently in 3.40 seconds: all semantic
transversals were exhausted after 36 LP-core cuts and 37 master iterations.

## Max-Q=2 searches completed

| campaign | radix pairs | fixed semantic forests | SAT | separator timeout |
|---|---:|---:|---:|---:|
| unguided 5+6 / 6+6 | 1,023 | 12,276 | 0 | 0 |
| LP-guided 5+6 | 299 | 19,136 | 0 | 0 |
| LP-guided 6+7 | 100 | 3,200 | 0 | 0 |
| LP-guided 5+7 | 156 | 7,488 | 0 | 0 |
| LP-guided 5+8 | 99 | 3,168 | 0 | 0 |
| LP-guided 5+9 | 56 | 896 | 0 | 0 |
| production-anchor 5+6 | 76 | 19,456 | 0 | 0 |
| production-anchor 5+7 | 57 | 7,296 | 0 | 0 |
| **total** | **1,866** | **72,916** | **0** | **0** |

Each fixed-forest separator was an integer max-Q=2 model and every reported
decision completed.  These campaigns reject the sampled generator/forest
families; they do not prove max-Q=2 infeasible at any expanded width.

## Direct coefficient-splitting controls

Starting from the verified max-Q=4 production formula:

- all 21 inequivalent one-coordinate expansions are exactly max-Q=3 UNSAT
  when the original 22 semantic representatives are retained;
- all 253 two-coordinate right-side expansions are exactly max-Q=3 UNSAT
  under the same retained representative matching;
- allowing unrestricted representatives for the 21 one-coordinate expansions
  produced 21 timeouts at 30 seconds and no incumbent.  These are unknown,
  not UNSAT.

Thus duplicating radix coordinates does not automatically split the existing
coefficient-4 separator into coefficient 2 or 3.  A successful low-alphabet
formula needs a nonlocal redesign of both the radix codebook and its selected
semantic transversal.

## Structural results retained

The logic-Benders work established exact reusable constraints:

1. a zero-energy unit-product row cannot contain an all-zero operand word;
2. with exactly `phi(p)` zeros, the zero-support bipartite graph is a matching;
3. with `K=phi(p)+s`, `s<=2`, the exact component requirement is
   `sum_v max(0,degree(v)-1) <= s`;
4. two zero edges sharing one endpoint cannot have Hamming-neighbor words at
   the other endpoint when all radix weights are nonzero modulo `p`.

The component-excess optimizer reduced natural 23-zero p=23 geometries from
`D=35` to `D=12`, while labelability requires `D<=1`.  The solver lower bound
remained zero, so this is a distance measurement rather than an impossibility
proof.

For 19 sampled infeasible forests, exact LP IIS shrinking produced cores of
only 3--8 selected zero rows (mean 5.16), rather than a 22-row whole-forest
no-good.  Depending on the radix multiplicities, one such cut eliminates
roughly `10^7.8` through `10^10.5` complete transversals.  This validates the
edge-master/Benders direction as a large algorithmic improvement even though
it has not yet found a new radix certificate.

## Next non-redundant attack

Do not continue random radix expansion or random forest sampling.  The next
model should synthesize a quadratic-separable semantic matching directly,
using conflicts learned from fixed-forest Farkas/IIS certificates.  The
master object should be the 22-edge transversal itself, with coefficient
feasibility as the theory oracle.  This reverses the current LP-guided scheme:
instead of using an arbitrary coefficient relaxation to rank forests, learn
clauses over forest edges from exact separator infeasibility.

## Implemented follow-up

Two fixed-radix Benders prototypes now implement that reversal:

- On the production 5+5 radix, the forest master closed max-|Q|<=2 exactly
  in 37 iterations and 3.40 seconds.
- On the first 5+6 anchor expansion
  `L=(1,2,4,6,10), R=(1,1,2,4,8,8)`, the unrestricted semantic-transversal
  master completed 71 exact-UNSAT oracle calls with no oracle timeouts before
  the bounded run ended.  Its master was not exhausted, so the radix remains
  unknown.

The companion pragmatic probes produced no new certificate: one unrestricted
p=23 max-|Q|<=3 expanded-radix run timed out, while n=25 and n=27 each checked
14 one-coordinate expansions times 512 exact fixed transversals (7,168 each)
without SAT or separator timeout.  Those n=25/n=27 results reject only the
sampled transversals, not the complete radices.

## Complete minimum-width census (2026-08-12)

The restored `.80` server completed the entire 5+5 quotient after the NumPy
workers were corrected from an accidental 64 OpenBLAS threads per process to
one thread.  All 269,412 canonical radix pairs were decided:

- 248,041 continuous-relaxation UNSAT;
- 21,371 bounded-integer UNSAT;
- 0 SAT;
- 0 unknown after six focused long-cap retries.

This is a complete solver-backed computational lower bound: an aux-free
max-|Q|<=2 p=23 leaf needs at least 11 radix variables.  The full checkpoint
tree and compressed archive are documented in `P23_COMPLETE_5X5_CENSUS.md`.
Independently checkable proof logging remains follow-up work for the 21,371
integer-UNSAT cases.

Active frontier campaigns on `.80` now use at most 60 of 128 cores:

- 44 exact Benders lanes covering every one-coordinate expansion of the
  current 5+5 production radix (weights 1..22 on either side);
- 12 exact 6+6 Benders lanes adding paired units `(u,u^-1)`;
- 4 joint 5+6 radix/QUBO synthesis lanes with 16-GiB per-process caps.

All solver and BLAS libraries are pinned to one CPU thread per lane.  The 56
Benders lanes have 1-GiB hard caps, giving a total worst-case memory ceiling
of 120 GiB (below half of the server's 251 GiB).  Every SAT incumbent must
pass exhaustive truth-table verification before promotion.
