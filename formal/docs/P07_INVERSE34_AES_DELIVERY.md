# Inverse34 AES local evidence

All 20 selected P07 statements have stock fresh, exact independent comparison and six-kernel Solution evidence. The current paper uses the direct mathematical generator `paperInverse34CipherQubo`. The same construction covers AES-128, AES-192 and AES-256, with the forward basis-4, basis-4 and basis-0 key polynomials respectively and the Inverse34 data polynomial with 125 byte auxiliaries. [Exact local receipt](../reports/a01-2447-current-paper-local-aes-correspondence-v1.json) · [Cipher encoding source](../CryptoQUBO/PaperInverse34CipherEncoding.lean) · [Stock fresh result](../reports/A01_FINAL_FRESH_P07_P20_INVERSE34_METRICS_v1.md).

| Current-paper clause | Mathematical correspondence |
| --- | --- |
| Nonnegative energy and encryption, decryption and trace witnesses | `paper_inverse34_cipher_qubo_global_nonnegative` and the three `paper_inverse34_cipher_qubo_encodes_*` theorems use the exact external key/plaintext/ciphertext positions and quantify over the full shared intermediate and auxiliary assignment. |
| Coefficients of the same generated QUBO | `paper_inverse34_cipher_polynomial_auxiliary_count` gives the dimension equality and `paper_inverse34_cipher_structural_polynomial` gives equality with the merged structural polynomial. `paper_inverse34_cipher_merged_metrics` transports the full bound and attaining index to `paperInverse34CipherQubo`. |
| Matrix conventions and maximum | The integer sorted-pair bound for the full cipher is 442,614. The diagonal maximum is attained at 234,808, giving the doubled symmetric maximum of 469,616. `paper_inverse34_cipher_real_symmetric_maximum` proves the undoubled real symmetric maximum of 234,808. The byte-level pair bound is a separate 418,176. |

The local result uses the full theorem statements and the saved exact checks. [Metric transport source](../CryptoQUBO/PaperInverse34MetricCorrespondence.lean) · [Real symmetric conversion](../CryptoQUBO/PaperSymmetricRealMetrics.lean) · [Current-paper result](../reports/CURRENT_PAPER_LOCAL_RESULT_20261126.md).

## Historical check sequence

A01 1932. The exact full-cipher merged metrics passed strict independent comparison for all three AES key sizes. All twenty selected P07 statements had independent comparisons and six-kernel Solution coverage at this checkpoint. [Full-cipher metrics](../reports/A01_P07_CIPHER_METRICS_INDEPENDENT_v1.md), [program metrics](../reports/A01_P07_PROGRAM_METRICS_INDEPENDENT_v1.md), [program encodings](../reports/A01_P07_PROGRAM_ENCODING_INDEPENDENT_v1.md).

A01 1927. Both exact undoubled real symmetric maxima passed strict independent comparison. Nine of twenty selected P07 statements have independent comparisons and all twenty retain six-kernel Solution coverage. [Exact maxima comparisons and terminals](../reports/A01_P07_REAL_MAXIMA_INDEPENDENT_v1.md).

A01 1926. Seven exact real matrix and cipher encoding statements passed strict independent comparison. All twenty retain six-kernel Solution coverage. Thirteen comparisons and final fresh remain open. [Exact comparisons and terminals](../reports/A01_P07_REAL_SEMANTICS_INDEPENDENT_v1.md).

A01 1904. Verified con-leche accepted all four exact integer statements in 664.6 seconds. Verified con-ron accepted all four exact integer statements in 606.6 seconds. 20 of the 20 selected P07 statements have six-kernel evidence on their respective exact exports. [Exact checker evidence](../reports/A01_P07_SELECTED_STATEMENT_NATIVE_COVERAGE_v2.md).

A01 1903. Lean4Lean accepted all four exact statements in 435.7 seconds. NanoDa accepted all four exact statements in 66.8 seconds. Paranoid Lean accepted all four exact statements in 469.2 seconds. NanoDa reported an axiom-printing warning with zero typechecker errors. [Exact checker evidence](../reports/A01_P07_EXACT_INTEGER_KERNELS_v2.md).

A01 1902. Verified con-ron accepted both exact AES maximum proofs in 718.7 seconds. Six native kernels have accepted the same digest. Sixteen of the twenty P07 statements now have six-kernel evidence. The shortened four-statement export contains 7,496 declarations. It removes 462 declarations, including all eight identified key/data and inverse-data dependencies. All four exact types match and the key-formula proof is the only changed proof shared with the prior export. Standard Lean accepted this shortened export in 351.3 seconds. [Exact checker evidence](../reports/A01_P07_EXACT_REAL_MAXIMA_CON_RON_v1.md).

A01 1901. Verified con-leche accepted both exact AES maximum proofs in 782.9 seconds. Standard Lean exited -15 after 420.1 seconds on the four-statement integer export (time_limit). [Exact checker evidence](../reports/A01_P07_EXACT_REAL_MAXIMA_CON_LECHE_v1.md).

A01 1900. Paranoid Lean accepted both exact AES maximum statements in 568.4 seconds. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_REAL_MAXIMA_PARANOID_v1.md).

A01 1899. Lean4Lean accepted both exact maximum statements in 542.3 seconds. NanoDa accepted both exact maximum statements in 83.4 seconds. NanoDa reported an axiom-printing warning with zero typechecker errors. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_REAL_MAXIMA_KERNELS_v1.md).

A01 1898. Standard Lean accepted both exact real maximum statements in 431.9 seconds. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_REAL_MAXIMA_STANDARD_v1.md).

A01 1897. All six native kernels accepted the same exact seven-statement export. [Exact checker coverage](../reports/A01_P07_EXACT_REAL_SEMANTICS_NATIVE_COVERAGE_v1.md).

A01 1896. Lean4Lean accepted all seven exact statements in 300.9 seconds. Lean’s paranoid checker accepted all seven exact statements in 330.7 seconds. NanoDa accepted all seven exact statements in 50.0 seconds. NanoDa reported one axiom-printing warning and zero typechecker errors. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_REAL_SEMANTICS_KERNELS_v1.md).

A01 1895. Standard Lean accepted the seven exact real-matrix statements in 238.8 seconds. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_REAL_SEMANTICS_STANDARD_v1.md).

A01 1894. All six native kernels accepted the same exact encryption and trace export. NanoDa reported the axiom-printing diagnostic with zero typechecker errors. [Exact checker coverage](../reports/A01_P07_EXACT_ENCRYPT_TRACE_NATIVE_COVERAGE_v1.md).

A01 1893. Lean4Lean accepted both exact statements in 293.5 seconds. Lean’s paranoid checker accepted both exact statements in 324.2 seconds. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_ENCRYPT_TRACE_KERNELS_v1.md).

A01 1892. Standard Lean accepted both exact statements from the reduced export in 231.7 seconds. [Exact proof and terminal evidence](../reports/A01_P07_EXACT_ENCRYPT_TRACE_STANDARD_v1.md).

A01 1891. Verified con-ron accepted the exact decryption export in 408.9 seconds. NanoDa accepted the same export in 49.7 seconds. All six native kernels accepted the same exact export. [Exact checker coverage](../reports/A01_P07_EXACT_DECRYPTION_NATIVE_COVERAGE_v1.md).

A01 1890. Lean’s paranoid checker accepted the exact decryption proof in 328.1 seconds. Verified con-leche also accepted it in 449.5 seconds. The final root union now includes all 20 accepted P07 direct Inverse34 statements. [Exact terminal and selection](../reports/A01_P07_EXACT_DECRYPTION_PARANOID_AND_SELECTION_v1.md).

A01 1889. Standard Lean accepted the exact full decryption theorem on the reduced export. Lean4Lean accepted the same export in 291.9 seconds. The checked byte-XOR proof removes all 16 field-addition decisions. [Exact target and results](../reports/A01_P07_EXACT_DECRYPTION_EXPORT_v1.md).

A01 1887. Lean4Lean accepted the byte-level merged bounds and sharp symmetric maximum on the standard-accepted export. The standard Lean checker accepted the complete all-key-size layout theorem in 175.3 seconds. [Terminal and dependency account](../reports/A01_P07_P20_COMPOSITIONAL_LAYOUT_NATIVE_v1.md).

A01 1886 isolated six exact formula, byte encoding and byte metric statements for independent checking. Lean4Lean exited -15 after reclaim (time_limit). The standard Lean checker accepted both exact byte-metric theorems from the two-statement export. The prior eleven-statement NanoDa result and the full-cipher validation boundary remain in the [dependency and checker report](../reports/A01_P07_P20_DIRECT_DEPENDENCY_CHECKS_v1.md).

Current real matrix semantics (A011844): [symmetric real cipher encoding](../reports/A01_P07_SYMMETRIC_REAL_CIPHER_ENCODING_v1.md). Generic integer/real Encodes equivalence and full encrypt/decrypt/trace for ALL AES key sizes preserve the offset and full auxiliary split. Ordinary scoped acceptance; final independent/fresh remains separate.

Current undoubled symmetric real maximum (A01 1843): [proved convention conversion](../reports/A01_P07_UNDOUBLED_SYMMETRIC_MAXIMUM_v1.md). Bound234808 and positive diagonal attainment for all AES key sizes, with the exact energy offset preserved. Ordinary scoped acceptance; final independent/fresh remains separate.

Current selected independent observation (A01 1842): [actual checker results](../reports/A01_P07_DIRECT_SELECTED_INDEPENDENT_CHECKS_v1.md). Passed: nanoda. All six passed: False. Final fresh/Challenge/Comparator remain separate.

Current merged metrics (A01 1841): [direct-program correspondence report](../reports/A01_P07_DIRECT_MERGED_COEFFICIENT_CORRESPONDENCE_v1.md), [selected metric roots](../plans/P07_DIRECT_PROGRAM_METRIC_ROOTS_20261117_v1.json). Full-cipher merged diagonal/pair bounds234808/442614 and attained doubled-symmetric maximum469616 now transfer to the clean direct generator through proved dimension/polynomial equality. Independent checks remain open.

Current ordinary mathematical route (A01 1840): [direct byte/full-cipher report](../reports/A01_P07_DIRECT_BYTE_AND_FULL_CIPHER_ENCODING_v1.md), [selected roots](../plans/P07_DIRECT_PROGRAM_FINAL_MATHEMATICAL_ROOTS_20261117_v1.json). Both direct byte and full AES128/192/256 semantics are accepted with 125 byte auxiliaries and forward keys4/4/0. Final independent validation is still open. The saved-source replay discussion below is preserved history and does not control completion.

> Scope correction at that checkpoint. The direct mathematical generator superseded the saved-source replay. The six source-bound theorems below remain accepted historical support at their recorded scope. [Cancellation receipt](../reports/A01_P07_LITERAL_REPLAY_CANCELED_DIRECT_MATH_ROUTE_v1.md).

## Historical source-bound Inverse34 contracts

The six selected existing contracts describe one composed AES QUBO for every `AesKeySize`: AES-128, AES-192 and AES-256. They retain the full key schedule, initial/final rounds, shared intermediate wires and complete auxiliary assignments. They are mathematical algorithm statements, with no saved-fixture or literal runtime requirement.

| Exact contract | Content |
| --- | --- |
| `optimized_inverse34_selected_cipher_byte_formula` | The data-byte certificate's polynomial is exactly `optimizedInverse34SourceQubo`. Its ports use the proved MSB8 input/output convention and 125 Boolean witnesses. |
| `optimized_inverse34_selected_cipher_key_formulas` | The key-byte polynomials are exactly `towerForward4MsbQubo` for AES-128/192 and `towerForward0MsbQubo` for AES-256. The inverse data-byte polynomial does not replace the forward key schedule. |
| `optimized_inverse34_selected_cipher_qubo_global_nonnegative` | Energy is nonnegative for every assignment to all external, intermediate and auxiliary coordinates, for each key size. |
| `optimized_inverse34_selected_cipher_qubo_encodes_encrypt` | The actual QUBO encodes `AesCipherExternalEncryptGraph size`. |
| `optimized_inverse34_selected_cipher_qubo_encodes_decrypt` | The same actual QUBO encodes `AesCipherExternalDecryptGraph size`. |
| `optimized_inverse34_selected_cipher_qubo_encodes_trace` | Its zero-witness projection is exactly existence of a consistent full internal AES trace after the proved logical unflattening. |

`Encodes` retains both witness directions and nonnegative energy. External coordinates contain the initial key, plaintext and ciphertext: `aesKeyWords size*32+256`. The hidden coordinates are exactly `aesCipherIntermediateCount size` plus the auxiliary count of the actual inverse-cipher constraint family; no local witness is substituted for a consistent shared-wire assignment. The external encryption/decryption graphs describe the mathematical AES algorithm. These theorem names do not assert unrelated API modes, historical export identity or empirical performance.

[The exact preparation record](../plans/P07_EXISTING_INVERSE34_CIPHER_PROOF_EXPORT_20261117_v1.json) binds all six full statements to the accepted ordinary owner evidence. All 374 actual imported mathematical modules match 2,244 source/artifact pins. The permitted axioms are exactly `propext`, `Quot.sound` and `Classical.choice`; saved exact type/axiom and standard owning-kernel results are reused. The [selected contract packet](../plans/PAPER_FINAL_ROOTS_AES_HASH_SEMANTICS_20261117_v1.json) retains the original finite formula/paper correspondence.
