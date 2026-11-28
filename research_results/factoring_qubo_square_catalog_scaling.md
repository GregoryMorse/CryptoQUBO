# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 16 | crt_square_catalog | ok | 170 | 154 | 7519317794 | 2446 | 0.017574100056663156 | 76963840 |
| 24 | crt_square_catalog | ok | 262 | 238 | 386128552223714 | 5382 | 0.02266720007173717 | 76996608 |
| 32 | crt_square_catalog | ok | 382 | 350 | 116178723348001325056 | 10232 | 0.037732800003141165 | 77475840 |
| 40 | crt_square_catalog | ok | 1051 | 1011 | 202527529211751562196 | 37952 | 4.839636000106111 | 276692992 |
| 48 | crt_square_catalog | ok | 1281 | 1233 | 213362338961924265436 | 46978 | 4.887618100037798 | 274182144 |
| 64 | crt_square_catalog | ok | 1752 | 1688 | 213807026366160783096 | 73252 | 7.298587800003588 | 372854784 |
| 128 | crt_square_catalog | ok | 3549 | 3421 | 320883335209882475363 | 213183 | 15.33289960003458 | 708292608 |
| 256 | crt_square_catalog | ok | 7167 | 6911 | 554754744707605592702 | 685657 | 34.18621800001711 | 1464664064 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
