# Geometric-radix nonunit semantic cores

These are recovered exact partial certificates from the 2026-08-01 server
campaign.  Every QUBO is globally nonnegative on the complete Boolean domain
and separates every invalid raw row, but only the recorded semantic subset is
required to attain zero.  Consequently none of these files is a catalog
entry; promotion requires full semantic closure and exhaustive verification.

| relation | radix (both operands) | active | zero closure | max `|Q|` | nonzero coefficients |
|---|---|---:|---:|---:|---:|
| `81, k=9` | `(1,2,3,3,3,3,9,18,39)` | 47 | 47 | 95 | 102 |
| `81, k=3` | `(1,1,1,1,4,9,10,18,36)` | 23 | 25 | 3,365 | 155 |
| `128, k=4` | `(1,2,3,7,9,17,32,57)` | 41 | 41 | 331 | 137 |
| `128, k=2` | `(1,1,3,5,9,17,32,60)` | 25 | 25 | 872 | 137 |

The radices were selected by the geometric-domain ordering in
`scripts/rank_complement_radices.py`.  Growth uses complete-left-fiber
semantics or the finer `--semantic-pairs` mode.  For nonunit targets a left
residue is considered covered only if all of its compatible right residues
are closed.
