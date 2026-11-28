# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 128 | gradeschool | ok | 4791 | 4663 | 1027 | 147330 | 0.6615256000077352 | 97611776 |
| 128 | karatsuba | ok | 3813 | 3685 | 49550 | 625935 | 5.38526060001459 | 173666304 |
| 128 | crt | ok | 2981 | 2859 | 1002 | 98527 | 5.737963600084186 | 164728832 |
| 128 | crt_square | ok | 2893 | 2765 | 401367241705551337667328 | 3903352 | 35.98200580000412 | 929259520 |
| 128 | montgomery | memory_limit | — | — | — | — | — | 2188218368 |
| 128 | difference_squares | ok | 2680 | 2553 | 358916879274238233942272 | 3252700 | 28.721033499925397 | 853581824 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
