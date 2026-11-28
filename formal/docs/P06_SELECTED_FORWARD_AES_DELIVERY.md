# Current-paper forward AES layouts

The AES mode correspondence in the current paper uses the exact finite
layout generators below. Each cipher theorem quantifies over AES-128,
AES-192 and AES-256. For each layout, the three checked contracts establish
global nonnegativity and encoding of the external FIPS encryption and
decryption graphs. Their `Encodes` statements quantify existentially over
the same intermediate wires and auxiliaries used by the generator.
[Selected P05 roots](../plans/PAPER_FINAL_ROOTS_P05_FORWARD32_LAYOUT_CIPHER_20261118_v1.json) ·
[Selected P06 roots](../plans/PAPER_FINAL_ROOTS_P06_LAYOUT_CIPHERS_20261118_v2.json).

| Layout | Finite byte program | Generator and local evidence |
|---|---|---|
| Forward32 | 141 wires, 125 byte auxiliaries, cache weight 6,973 | `paperForward32CipherFlatQubo`. [Lean](../CryptoQUBO/PaperForward32Cipher.lean) · [Fresh](../reports/A01_FINAL_FRESH_P05_FORWARD32_LAYOUT_CIPHER_v1.md) |
| Forward29 | 217 wires, 201 byte auxiliaries | `paperForward29CipherQubo`. [Lean](../CryptoQUBO/PaperForward29Cipher.lean) · [Fresh](../reports/A01_FINAL_FRESH_P06_FORWARD29_LAYOUT_CIPHER_v1.md) |
| Rebased32 | 134 wires, 118 byte auxiliaries, cache weight 4,707 | `paperRebased32CipherQubo`. [Lean](../CryptoQUBO/PaperRebased32Cipher.lean) · [Fresh](../reports/A01_FINAL_FRESH_P06_REBASED32_LAYOUT_CIPHER_v1.md) |

The forward layouts supply their own forward byte certificate to the generic
variable-auxiliary cipher construction for the data rounds and key schedule.
The checked index identities identify the plaintext, ciphertext, initial
key words and generated key words. The key recurrence identifies the exact
expanded key. The default tower mode's five selected statements cover both
endpoint graphs, nonnegativity and both dimension counts. Thus the default
encryption and decryption modes for all three sizes share their exact
mathematical graph and wire conventions. [Coordinates](../reports/A01_FINAL_FRESH_P06_COORDINATES_v1.md) ·
[Key recurrence](../reports/A01_FINAL_FRESH_P06_KEY_RECURRENCE_v1.md) ·
[Tower semantics](../reports/A01_FINAL_FRESH_P06_TOWER_SEMANTICS_v1.md) ·
[Tower counts](../reports/A01_FINAL_FRESH_P06_TOWER_COUNTS_v1.md).

The byte-witness counts belong to the indicated finite layouts. Forward32
has total physical dimensions 35,688, 40,608 and 49,252 in key-size order.
The benchmark observations retain their published scope. The Inverse34
construction has a separate inverse data polynomial and prescribed forward
key polynomials. [Forward32 dimension theorem](../CryptoQUBO/PaperForward32Cipher.lean) ·
[Inverse34 correspondence](P07_INVERSE34_AES_DELIVERY.md) ·
[Benchmark scope](../reports/CURRENT_D04_TABLE3_PROVENANCE_v1.md).

## Historical selected-source preparation

The existing selected-source owner provides two full-cipher mathematical constructions, each quantified over AES-128, AES-192 and AES-256. For each construction, three selected theorems prove global nonnegativity and encoding of the external encryption and decryption graphs. [The exact preparation record](../plans/P06_EXISTING_SELECTED_FORWARD_CIPHER_PROOF_EXPORT_20261117_v1.json) retains all six full statements and their accepted ordinary type/axiom/owning-kernel evidence.

| Construction | Exact byte polynomial | Boolean byte witnesses | Selected theorem prefix |
| --- | --- | ---: | --- |
| forward29 | `optimizedForward29SourceQubo` | 201 | `optimized_forward29_selected_cipher_qubo_` |
| rebased32 | `optimizedRebased32SourceQubo` | 118 | `optimized_rebased32_selected_cipher_qubo_` |

Each prefix has `global_nonnegative`, `encodes_encrypt` and `encodes_decrypt`. The witness counts are the exact certificate parameters, not a global optimality claim. The finite source polynomial and port conventions remain those of the accepted byte certificates.

The forward construction uses its selected forward byte certificate for both data rounds and key-schedule substitutions: `aesVariableAuxCipherConstraints` concatenates `aesCipherKeyConstraints byte.qubo byte.encodes size` with the selected round constraints. Thus forward29 uses its own 201-witness polynomial in both places, and rebased32 its own 118-witness polynomial. These are distinct constructions from the inverse34 cipher, whose inverse data polynomial and separate default forward key polynomials are documented in [P07](P07_INVERSE34_AES_DELIVERY.md). Their counts or key associations must not be interchanged.

Both QUBOs retain all key-schedule and round relations, external key/plaintext/ciphertext coordinates, shared intermediate wires and the exact auxiliary count of their actual constraint families. `Encodes` proves nonnegative energy for every assignment and both directions of the existential zero-witness equivalence. A decryption-graph theorem describes the same full AES relation; it does not replace this forward construction by a different inverse-byte implementation or assert unrelated API modes.

The completed preparation matches all 860 actual imported project modules and 5,160 source/artifact pins to the existing accepted owner evidence, with no missing or changed artifact. No new compiler, type, axiom or owning-kernel job was run. This is preparation and correspondence evidence; no new native Challenge/Comparator result, original parent closure, final fresh check or whole-paper completion is claimed here. Reuse the completed preparation without rerunning its historical receipt reads. Historical ledgers and all proof statuses remain unchanged.
