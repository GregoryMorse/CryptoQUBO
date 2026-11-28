# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 128 | gradeschool | ok | 4791 | 4663 | 1027 | 147330 | 0.618882599985227 | 96985088 |
| 128 | karatsuba | ok | 3813 | 3685 | 49550 | 625935 | 5.18448840000201 | 163921920 |
| 128 | toom2 | ok | 4573 | 4445 | 23868 | 274119 | 1.8570046999957412 | 121868288 |
| 128 | toom3_gmp | ok | 5195 | 5067 | 2339762388074021 | 318478 | 1.682672500028275 | 127266816 |
| 128 | toom3_cook | ok | 4932 | 4804 | 745374 | 263247 | 1.547000000020489 | 122380288 |
| 128 | toom4 | ok | 5873 | 5745 | 45097992824169 | 329167 | 1.4770556000294164 | 130531328 |
| 128 | toom4_cook | ok | 6348 | 6220 | 15634794897 | 375280 | 1.7390100000193343 | 155852800 |
| 128 | crt | ok | 2981 | 2859 | 1002 | 98527 | 5.602562399930321 | 169623552 |
| 128 | crt_square | ok | 2893 | 2765 | 401367241705551337667328 | 3903352 | 37.45968329999596 | 929148928 |
| 128 | montgomery | memory_limit | — | — | — | — | — | 2189197312 |
| 128 | difference_squares | ok | 2680 | 2553 | 358916879274238233942272 | 3252700 | 31.31426969997119 | 852512768 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
