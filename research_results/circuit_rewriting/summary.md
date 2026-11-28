# Circuit-rewriting results

Budgets are total local allowances derived from the selected global CRT target. `reserved` includes domain penalties and any explicitly reserved adapter width. Generated circuit QUBOs are exhaustively truth-table validated on every cared row. Exposed XOR quotient bits are counted once when reused as circuit signals.

| modulus | relation | representation | status | budget | seed aux | circuit aux | reserved | total aux | max coefficient | quadratic terms | required scale | best source |
|---:|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| [7](predicate7-k1-canonical.json) | fixed_product | canonical-relation-predicate | sat | 34 | 20 | 12 | 0 | 12 | 10 | 55 | 0.356 | monomial-rewrite-20 |
| [7](square7-canonical.json) | square | canonical-binary | sat | 29 | 9 | 9 | 1 | 10 | 8 | 36 | 0.356 |  |
| [11](predicate11-k1-canonical.json) | fixed_product | canonical-relation-predicate | sat | 42 | 33 | 26 | 0 | 26 | 14 | 115 | 0.626 | monomial-rewrite-6 |
| [11](square11-canonical.json) | square | canonical-binary | sat | 35 | 18 | 15 | 2 | 17 | 22 | 71 | 0.491 |  |
| [13](predicate13-k1-canonical.json) | fixed_product | canonical-relation-predicate | sat | 45 | 39 | 37 | 0 | 37 | 20 | 155 | 0.833 | monomial-rewrite-14 |
| [13](square13-canonical.json) | square | canonical-binary | sat | 38 | 26 | 24 | 1 | 25 | 22 | 95 | 0.676 |  |
| [29](predicate29-k1-canonical.json) | fixed_product | canonical-relation-predicate | over_budget | 59 | 116 | 102 | 0 | 102 | 48 | 415 | 1.75 | monomial-rewrite-30 |
| [29](square29-canonical.json) | square | canonical-binary | sat | 59 | 67 | 57 | 2 | 59 | 80 | 230 | 1.012 | monomial-rewrite-4 |
| [43](fixed-product43-canonical.json) | fixed_product | canonical-binary | over_budget | 66 | 122 | 122 | 5 | 127 | 250 | 949 | 1.95 | monomial-rewrite-0 |
| [43](predicate43-k1-canonical.json) | fixed_product | canonical-relation-predicate | over_budget | 66 | 173 | 172 | 0 | 172 | 88 | 768 | 2.641 | monomial-rewrite-36 |
| [43](square43-canonical.json) | square | canonical-binary | over_budget | 66 | 123 | 119 | 3 | 122 | 116 | 489 | 1.874 | monomial-rewrite-40 |
| [64](square64-canonical.json) | square | canonical-binary | sat | 72 | 29 | 12 | 0 | 12 | 7 | 49 | 0.167 | monomial-rewrite-2-quotient-rewrite |
| [73](fixed-product73-canonical.json) | fixed_product | canonical-binary | over_budget | 75 | 233 | 230 | 4 | 234 | 160 | 785 | 3.15 | monomial-rewrite-1 |
| [73](square73-canonical.json) | square | canonical-binary | over_budget | 75 | 208 | 208 | 2 | 210 | 834 | 1860 | 2.827 | monomial-rewrite-0 |
| [81](fixed-product81-canonical.json) | fixed_product | canonical-binary | over_budget | 77 | 166 | 166 | 54 | 220 | 572 | 1335 | 2.892 | monomial-rewrite-0 |
| [81](square81-canonical.json) | square | canonical-binary | over_budget | 77 | 263 | 263 | 2 | 265 | 612 | 2584 | 3.483 | monomial-rewrite-0 |
| [128](square128-canonical.json) | square | canonical-binary | sat | 84 | 56 | 22 | 0 | 22 | 7 | 96 | 0.262 | additional-circuit-0 |
| [256](square256-canonical.json) | square | canonical-binary | sat | 96 | 120 | 30 | 0 | 30 | 7 | 131 | 0.312 | additional-circuit-0 |
| [512](square512-canonical.json) | square | canonical-binary | sat | 108 | 236 | 41 | 0 | 41 | 7 | 179 | 0.38 | additional-circuit-0 |
| [1024](square1024-canonical.json) | square | canonical-binary | sat | 120 | 433 | 52 | 0 | 52 | 7 | 227 | 0.433 | additional-circuit-0 |
