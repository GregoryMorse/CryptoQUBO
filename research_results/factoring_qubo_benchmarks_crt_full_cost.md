# Factoring QUBO structural benchmarks

| bits | method | status | variables | auxiliary_variables | max_abs_coefficient | quadratic_terms | build_seconds | peak_rss_bytes |
|---|---|---|---|---|---|---|---|---|
| 64 | crt | ok | 902 | 844 | 34944 | 22275 | 5.553852600045502 | 154640384 |
| 128 | crt | ok | 2092 | 1970 | 65536 | 87593 | 9.817623800016008 | 174288896 |
| 256 | crt | ok | 4657 | 4407 | 262148 | 316357 | 24.148724600090645 | 231907328 |

Every successful row includes a zero-energy check of the known factor witness. A limited row is not an extrapolated result.
