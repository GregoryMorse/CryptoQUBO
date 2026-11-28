# Hash circuits, QUBOs and preimages

The selected MD5, SHA1 and SHA256 mathematical contracts quantify over every finite named message-bit list, every primary assignment, arbitrary wire aliases and both values of `b6`. That Boolean selects the B=6 and B=1 constructions. The digest-equality relation belongs to the generator, rather than to a saved matrix, test vector or particular message.

Each symbolic-digest theorem proves that the whole padded-chain QUBO is nonnegative on every complete assignment and has an auxiliary zero witness exactly when its named digest output equals the independent bit-digest function. The complete circuit, padding, word/bit order, serializations, auxiliary witnesses and constant offsets are retained through the existing composition proofs. Target-state surjectivity makes every128/160/256-bit output state available. It does not assert that each digest has a message preimage.

| Hash | Digest target width | Mathematical message-domain convention |
| --- | --- | --- |
| MD5 | 128 bits | Total `md5RFCBitDigest` on finite bit lists, with its defined RFC padding/length convention |
| SHA1 | 160 bits | Option-valued `sha1FipsBitDigest`; admissible bit length is strictly below `2^64` |
| SHA256 | 256 bits | Option-valued `sha256FipsBitDigest`; admissible bit length is strictly below `2^64` |

The fixed-target constructions restrict all digest output wires to the supplied target bits. Their `*_fixed_digest_qubo_encodes` theorems retain all offsets and give exactly the corresponding digest preimages. They add no preimage-existence premise. If the target is absent from the declared primary-message domain, `*_preimage_empty` gives strictly positive energy at every complete assignment. For SHA, `*_preimage_outside_domain` also gives strictly positive energy when message length is at least `2^64`; the extra constant in the symbolic QUBO enforces the Option-valued domain boundary.

The fourteen selected roots comprise symbolic encoding, target-state surjectivity, fixed encoding and empty-preimage results for each hash, plus the two SHA out-of-domain results. [Exact statements and reused ordinary proof evidence](../plans/P09_EXISTING_HASH_PREIMAGE_PROOF_EXPORTS_20261117_v1.json) bind both original owners and all80 actual imported project modules to accepted source/artifact identities. The [native exported-proof results](../reports/A01-P09-native-proof-results-v1.json) record the actual terminals for two exports and six independent proof kernels on each.

The separately selected P08 all-bit model-agreement theorems connect these statements to the independent reference algorithms. P09 covers the finite mathematical encoding and preimage relation. Cryptographic inversion feasibility, observed benchmarks and whole-paper verification have separate evidence.

Strict Comparator accepted the three target-state surjectivity statements. Verified con-leche and con-ron passed their shared targeted Solution export. Each theorem’s declaration closure matches its earlier export checked by Lean default, Lean paranoid, Lean4Lean and NanoDa. [Target-state results](../reports/A01_P09_TARGET_STATES_INDEPENDENT_v1.md).

Both earlier full exports passed four native kernels. MD5 exhausted `whnfCore` fuel at `md5_blocks_constraint_relation._unary`. The combined SHA export hit the existing memory guard with four workers and exhausted fuel at `sha1_blocks_constraint_relation._unary` with one worker. All failures and both NanoDa axiom-printer diagnostics are preserved. [Full-export results](../reports/A01_P09_HASH_PREIMAGE_PARTIAL_NATIVE_DELIVERY_v1.md).

The V10 and V11 proofs preserve the exact MD5 block relation and passed the owning Lean checker and exact audits. Verified con-leche exhausted fuel in the abstract compiler induction in V10 and in the separate cons composition in V11. V12 moved state-witness composition into a theorem over plain predicates and passed both verified C-family kernels. The three final MD5 statements then passed strict Comparator and all six kernels on one exact Solution with the V12 relation proof. [MD5 replay diagnostics](../reports/A01_P09_MD5_SEPARATED_INDUCTION_v1.md), [MD5 final-statement results](../reports/A01_P09_MD5_STATE_WITNESS_DELIVERY_v1.md).

The four final SHA1 statements and the four final SHA256 statements each passed strict Comparator and all six kernels on their respective exact Solution exports. Each export uses the checked state-witness proof for its block relation and retains the SHA length gate at `2^64`. Together with MD5 and the three target-state results, this completes strict comparison and six-kernel coverage for all fourteen P09 statements. The existing selected fresh record covers all fourteen types. [SHA1 final-statement results](../reports/A01_P09_SHA1_STATE_WITNESS_DELIVERY_v1.md), [SHA256 final-statement results](../reports/A01_P09_SHA256_STATE_WITNESS_DELIVERY_v1.md).

## Capped local validation and protected delivery

| Comparator entry | Original types covered |
| --- | --- |
| [Target states](../comparator-p09-target-states-v2.json) | Three target-state surjectivity results |
| [MD5 composition](../comparator-p09-md5-preimage-composition-v1.json) | Symbolic and fixed-target encoding, empty-preimage positivity |
| [SHA-1 composition](../comparator-p09-sha1-preimage-composition-v1.json) | The same three types and out-of-domain positivity |
| [SHA-256 composition](../comparator-p09-sha256-preimage-composition-v1.json) | The same four types with the full 256-bit target |

Use both staged block-proof patches for the source-built Solutions.
The checked compositions recover the canonical polynomials and exact
original types. The four local entries form a disjoint cover of the
fourteen selected statements. Matching GitHub CI and protected
acceptance on the authorized public commit remain open.
[Exact placement and checked inputs](../reports/a01-2434-p09-sha256-composition-v1.json) ·
[Snapshot instructions](../plans/PUBLIC_SNAPSHOT_INPUTS_20261126.md).
