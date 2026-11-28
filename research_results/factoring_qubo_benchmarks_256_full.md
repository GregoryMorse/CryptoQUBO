# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 256 | gradeschool | ok | 17988 | 17732 | 4099 | 970221 | 4.717121499939822 | 238891008 |
| 256 | karatsuba | ok | 11676 | 11420 | 284616 | 6333786 | 92.64167299994733 | 1377513472 |
| 256 | toom2 | ok | 13275 | 13019 | 116148 | 2484724 | 27.47431570000481 | 483655680 |
| 256 | toom3_gmp | ok | 14913 | 14657 | 22205549454711661687883166075 | 2396363 | 19.979614600073546 | 468430848 |
| 256 | toom3_cook | ok | 13573 | 13317 | 1919232 | 1903985 | 17.98064019996673 | 439885824 |
| 256 | toom4 | ok | 15618 | 15362 | 400294346532211759461141 | 1857431 | 12.499600099981762 | 453586944 |
| 256 | toom4_cook | ok | 15330 | 15074 | 32527693363 | 1808216 | 13.382520899991505 | 406974464 |
| 256 | crt | ok | 7726 | 7476 | 1579 | 410805 | 10.048464699997567 | 269021184 |
| 256 | crt_square | memory_limit | — | — | — | — | — | 2247131136 |
| 256 | montgomery | memory_limit | — | — | — | — | — | 2192121856 |
| 256 | difference_squares | memory_limit | — | — | — | — | — | 2228621312 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
