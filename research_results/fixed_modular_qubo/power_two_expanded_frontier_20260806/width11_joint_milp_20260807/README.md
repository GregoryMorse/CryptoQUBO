# Width-11 direct joint-MILP results (2026-08-07)

These are direct ideal-QUBO feasibility searches.  They choose one
representative in every arithmetic fiber and the complete normalized
quadratic separator simultaneously; they impose no Sidon or affine-plane
surrogate.

All three four-hour runs ended at the Gurobi time limit without a
positive-margin incumbent:

| file | state basis | shell | nodes | result |
|---|---|---|---:|---|
| `rank0.json` | `(1,2,4,8,16,7,7,13,25)` | standard | 328 | timeout |
| `rank1.json` | `(1,2,4,8,16,7,11,21,29)` | standard | 214 | timeout |
| `w16.json` | `(8,16,24,28,1,4,15,21,16)` | majority-derived affine shell | 206 | timeout |

Each model used 16 total tile variables, 65,536 global rows, and 136 spin
features.  The standard-shell fibers had 16 representatives each; the
majority-derived shell had 8 or 24.  Every result reports normalized margin
zero, no selected rows, no coefficients, and `verified=false`.

These are unresolved searches, not infeasibility certificates.  The direct
joint formulation remains validated by its exact `r=8` and `r=9` positive
controls, but this batch neither constructs nor excludes an overhead-four
width-11 exposure.
