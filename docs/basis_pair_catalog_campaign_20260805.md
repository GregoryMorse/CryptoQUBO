# Zero-auxiliary basis-pair catalog campaign

## Objective

Enumerate the complete chosen radix universe rather than stopping at the first
successful radix, and record every zero-auxiliary existential QUBO.  The
resulting incidence data are intended for structural analysis: which radix
features predict feasibility, which symmetries preserve it, and where the
first width transition occurs.

The discovery priority is:

1. zero auxiliaries;
2. minimum variable width / radix redundancy;
3. coefficient polishing only after a representative codebook is known;
4. sparsity after maximum coefficient size.

## Exact search model

`scan_modular_basis_pair_catalog.py` uses the same existential
all-substitutions semantics as
`iqp_ideal_qubo_encoding_allsubs` / `ilp_ideal_qubo_encoding_allsubs`: every
valid semantic residue class jointly chooses exactly one zero-energy raw
representative.  The implementation is a vectorized Gurobi formulation rather
than the legacy row-by-row builder.

For each radix candidate it first relaxes the binary representative selectors.
If that LP is infeasible, the bounded integer model is also infeasible and no
branch-and-bound search is needed.  LP feasibility is only a prefilter: every
survivor is still solved as an integer model and every returned coefficient
vector is exhaustively verified over the complete Boolean cube.

All negative results currently mean infeasible within the recorded coefficient
bound.  They are not unbounded impossibility certificates.

## Fixed modular multiplication

The initial universe uses minimum-width, sorted, no-wrap complete-sequence
radices and canonical unordered operand pairs.  For a prime `p`, only `k=1`
needs direct search for nonzero targets:

```
(L, R, k=1) -> (L, sort(k R mod p), k)
```

is an exact coordinate transport with unchanged coefficients and unchanged raw
zero words.  The transported catalog therefore covers every nonzero `k`.
`k=0` is a separate orbit, but for primes it is solver-free for every radix
pair: `Hamming(L)*Hamming(R)` has maxQ=1. It is generated, not searched.

Completed direct scans at coefficient bound 8192/65536:

| p | bases | unordered pairs | SAT | LP-rejected | integer-rejected |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 0 | 0 |
| 3 | 2 | 3 | 3 | 0 | 0 |
| 5 | 5 | 15 | 15 | 0 | 0 |
| 7 | 2 | 3 | 3 | 0 | 0 |
| 11 | 13 | 91 | 89 | 0 | 2 |
| 13 | 6 | 21 | 8 | 9 | 4 |

The first 89 of 7503 pairs at `p=17` form a timing pilot: 88 SAT and one
timeout at the short discovery limit.  This is deliberately not reported as a
complete `p=17` census.

The full minimum-width workload through `p=41` is dominated by `p=37` and
`p=41`:

| p | bases | unordered pairs |
|---:|---:|---:|
| 17 | 122 | 7,503 |
| 19 | 95 | 4,560 |
| 23 | 45 | 1,035 |
| 29 | 6 | 21 |
| 31 | 2 | 3 |
| 37 | 854 | 365,085 |
| 41 | 554 | 153,735 |

These cases are ready for deterministic sharding; each JSONL record is keyed
by the global pair index, and terminal results are skipped on restart while
timeouts are retried.

## Variable-output modular squaring

The square catalog is the cache relation `Y == X^2 (mod m)`, with independent
input and output radices.  It is not the smaller fixed-target relation
`X^2 == k`.  Input/output roles are distinct, so their Cartesian product is
enumerated rather than quotienting by operand swap.

An exact local no-wrap pilot through `m=16` tested 1067 radix pairs and found
899 zero-auxiliary certificates.  Selected transition counts are:

| m | pairs | SAT | LP-rejected | integer-rejected |
|---:|---:|---:|---:|---:|
| 9 | 400 | 399 | 0 | 1 |
| 10 | 289 | 264 | 10 | 15 |
| 11 | 169 | 122 | 28 | 19 |
| 12 | 100 | 63 | 18 | 19 |
| 13 | 36 | 3 | 30 | 3 |
| 14 | 16 | 0 | 16 | 0 |
| 15 | 4 | 0 | 4 | 0 |
| 16 | 1 | 0 | 1 | 0 |

At `m=13`, the three newly found no-wrap certificates are:

```
X=(1,2,4,7) Y=(1,2,3,6)
X=(1,2,4,8) Y=(1,2,3,7)
X=(1,2,4,8) Y=(1,2,3,6)
```

The absence of no-wrap solutions at 14--16 does not conflict with the existing
cache. For example, the cached `m=16` output radix `(1,3,5,8)` is genuinely
modular and is outside the no-wrap complete-sequence universe.  A second,
wrapped-radix campaign is therefore necessary.  That universe is much larger
and should be server-sharded rather than run as one workstation process.

## Running server campaign

The 128-core server is currently running 54 one-thread scanner processes in
the first wave. The latest non-blocking merge contains 571 native verified
certificates and 6227 compact text rows after exact nonzero-target transport.
Its scan snapshot contains 459 SAT results, 3291 LP-proved bounded failures,
496 integer-proved bounded failures, and 9255 short-limit timeouts.  A timeout
is retained as unknown and must be retried; it is never counted as a negative
result.  The large timeout count is concentrated in the short 0.5/5-second
width-six shards and is therefore a retry queue, not evidence that the basis
family fails.

The local campaign driver adds a later modular-output square wave.  With
no-wrap input bases and every nonzero modular output basis covering the square
residues, that wave contains 6,619,389 ordered pairs through `m=32` excluding
29.  It is split into eight one-thread shards for each width-five modulus.

## Artifacts

- `research_results/fixed_modular_qubo/basis_catalog_20260805v2/qubo_basis_catalog.jsonl`:
  authoritative verified native certificates.
- `research_results/fixed_modular_qubo/basis_catalog_20260805v2/qubo_basis_catalog.txt`:
  compact generated catalog, with one representative per target unit orbit.
- `scripts/scan_modular_basis_pair_catalog.py`: resumable/shardable scanner,
  LP filter, integer solver, exhaustive verifier, and optional inline polish.
- `scripts/polish_modular_basis_pair_catalog.py`: separate catalog-wide
  lexicographic coefficient polish.
- `scripts/merge_modular_basis_pair_catalog.py`: deterministic JSON/text merge.
- `scripts/run_basis_catalog_campaign.sh`: high-core no-wrap campaign through
  `p=41` and `m=32` (except the separate `m=29` square campaign).
- `scripts/run_basis_catalog_extensions.sh` and
  `scripts/run_basis_catalog_retries.sh`: already-queued compact-output,
  expanded-width, and unknown-status closure waves.
- `scripts/run_basis_catalog_full_modular_square_extensions.sh`: the missing
  6.6-million-pair full-width modular-output square wave, queued only after the
  earlier retry marker so it cannot contend with the active searches.

The authoritative merged catalog records the current `maxQ` and `nnz` and
labels whether the lexicographic polish was proved optimal, improved only
partially, merely attempted, or not attempted. Unpolished large-shard
discoveries remain verified certificates and can subsequently be improved
without repeating representative discovery.
