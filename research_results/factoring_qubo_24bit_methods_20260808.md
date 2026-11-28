# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 24 | gradeschool | ok | 185 | 161 | 8320 | 3606 | 0.014322400093078613 | 99172352 |
| 24 | karatsuba | ok | 205 | 181 | 123869 | 8968 | 0.045512699987739325 | 99848192 |
| 24 | crt | ok | 233 | 216 | 97 | 2192 | 0.8100368999876082 | 149094400 |
| 24 | crt_square_catalog | ok | 262 | 238 | 386128552223714 | 5382 | 0.022480999818071723 | 102649856 |
| 24 | difference_squares | ok | 155 | 132 | 342927335227392 | 11935 | 0.05358380009420216 | 100511744 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
