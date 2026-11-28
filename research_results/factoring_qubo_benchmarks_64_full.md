# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 64 | gradeschool | ok | 1320 | 1256 | 259 | 24163 | 0.09842180006671697 | 83902464 |
| 64 | karatsuba | ok | 1223 | 1159 | 7568 | 58258 | 0.28116450004745275 | 81858560 |
| 64 | toom2 | ok | 1577 | 1513 | 4604 | 31025 | 0.1460668999934569 | 81068032 |
| 64 | toom3_gmp | ok | 1877 | 1813 | 264138786 | 50585 | 0.19367069995496422 | 82677760 |
| 64 | toom3_cook | ok | 1930 | 1866 | 301520 | 47492 | 0.18416029994841665 | 82771968 |
| 64 | toom4 | ok | 2412 | 2348 | 322773945 | 79637 | 0.2722495999187231 | 85917696 |
| 64 | toom4_cook | ok | 2900 | 2836 | 7198199529 | 103228 | 0.3542938999598846 | 97038336 |
| 64 | crt | ok | 1247 | 1189 | 751 | 27089 | 3.5538152999943122 | 156291072 |
| 64 | crt_square | ok | 930 | 866 | 56649785891621634581584 | 343020 | 2.124711100012064 | 133496832 |
| 64 | montgomery | ok | 1971 | 1877 | 151115736428791331823616 | 1337039 | 9.963192299939692 | 310132736 |
| 64 | difference_squares | ok | 858 | 795 | 24262541430042936069568 | 293819 | 1.7794821999268606 | 125923328 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
