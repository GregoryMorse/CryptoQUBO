# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 16 | crt_square_catalog | ok | 170 | 154 | 7519317794 | 2446 | 0.015887799905613065 | 76296192 |
| 24 | crt_square_catalog | ok | 262 | 238 | 386128552223714 | 5382 | 0.026722699869424105 | 76324864 |
| 32 | crt_square_catalog | ok | 382 | 350 | 116178723348001325056 | 10232 | 0.03959900001063943 | 77914112 |
| 40 | crt_square_catalog | ok | 1051 | 1011 | 202527529211751562196 | 37952 | 4.9394684000872076 | 272162816 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
