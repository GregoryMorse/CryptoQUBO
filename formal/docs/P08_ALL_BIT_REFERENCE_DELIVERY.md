# All-bit digest/reference agreement

The three existing theorems state equality of the MD5, SHA-1 and SHA-256 mathematical digest models with their respective RFC/FIPS reference definitions, for every finite `message : List Bool`:

| Exact theorem | Equality |
| --- | --- |
| `CryptoQUBO.md5_model_all_bits` | `md5ModelBitDigest message = md5RFCBitDigest message` |
| `CryptoQUBO.sha1_model_all_bits` | `sha1ModelBitDigest message = sha1FipsBitDigest message` |
| `CryptoQUBO.sha256_model_all_bits` | `sha256ModelBitDigest message = sha256FipsBitDigest message` |

There is no byte-alignment premise. MD5 uses the total RFC bit model. The SHA models are Option-valued: the digest domain has message length less than `2^64`; outside that domain the model and reference both return `none`. Equality does not assert a digest exists beyond that boundary. These are mathematical algorithm correspondences, with no literal runtime or exported-fixture requirement.

The [exact preparation record](../plans/P08_EXISTING_ALL_BIT_REFERENCE_PROOF_EXPORTS_20261117_v1.json) binds the full statements and existing ordinary evidence to both owning modules and all 14 actual imported project mathematical modules. All 84 source/artifact pins match accepted evidence. Existing exact type, axiom and owning-kernel results were reused. The MD5 theorem's exact audited axioms are `propext` and `Quot.sound`; the SHA theorems additionally use `Classical.choice`. Each native export explicitly includes the permitted three axioms; this does not enlarge the exact audited dependency set of the MD5 theorem.

The [native result](../reports/A01-P08-native-proof-results-v1.json) records two proof exports and twelve kernel commands, all exit 0: Lean default, Lean paranoid, Lean4Lean, NanoDa and verified con-leche/con-ron for each export. Verified C-family checks explicitly use one worker. NanoDa checked 2,244 MD5 declarations and 2,838 SHA declarations, with zero typechecker errors and one retained nonfatal `Unable to print axioms` diagnostic per export. Exact tools, all nine package revisions, strict axiom controls and closing guards remain recorded.

Strict Comparator accepted the three exact statements using those same two Solution exports. The alternate proofs compose the matching block folds with serialization and preserve the SHA length boundary. The separate P09 hash-QUBO block-relation C-family checks and final selected fresh verification remain open. Zero original IDs closed, and both ledgers retain their previous statuses. [Independent comparison](../reports/A01_P08_DIGEST_REFERENCE_INDEPENDENT_v1.md).
