# P09 SHA256 selected-statement checks

The four remaining SHA256 statements passed strict Comparator and all six proof kernels on the same Solution export.

| Exact statement | Checked claim |
| --- | --- |
| `CryptoQUBO.sha256_symbolic_digest_qubo_encodes` | Nonnegative symbolic energy and a zero witness exactly when the named output equals the SHA256 digest. |
| `CryptoQUBO.sha256_fixed_digest_qubo_encodes` | Zero energy projects to exactly the preimages of an arbitrary 256-bit target. |
| `CryptoQUBO.sha256_preimage_empty` | Energy is strictly positive on every complete assignment when the target has no preimage. |
| `CryptoQUBO.sha256_preimage_outside_domain` | Energy is strictly positive on every complete assignment when the message bit length is at least `2^64`. |

The Solution preserves the original four theorem bodies and replaces only the proof of the shared SHA256 block relation. The replacement reuses the checked SHA chain witness composition and induction with the existing 256-bit state-surjectivity theorem. The complete statement, recursive generator, lifted wires, state equations, offsets and length boundary are retained. The focused relation and the independently written Challenge both passed the owning Lean checker and their exact type and axiom audits. The only axioms were `Classical.choice`, `Quot.sound` and `propext`. [Block relation](../PaperSha256BlockRelation.lean), [Challenge](../PalomarP09Sha256Challenge.lean), [relation audit](A01-P09-sha256-state-witness-audit-v1.log), [Challenge audit](A01-P09-sha256-final-state-witness-challenge-audit-v1.log).

Lean default ran inside Comparator. Lean paranoid, Lean4Lean, NanoDa, verified con-leche and verified con-ron also exited 0 on the Solution. NanoDa reported zero typechecker errors and one nonfatal axiom pretty-printer diagnostic. The first focused con-leche launch exited 1 in the wrapper because the executable name was misspelled. It started no checker; the corrected invocation passed. The earlier combined SHA export's fuel and memory failures remain in its own record. [Comparator](A01-P09-sha256-final-state-witness-comparator-v1.log), [NanoDa](A01-P09-sha256-final-state-witness-nanoda-v1.log), [terminal and dependency receipt](A01-P09-sha256-final-state-witness-results-v1.json), [historical failures](A01_P09_HASH_PREIMAGE_PARTIAL_NATIVE_DELIVERY_v1.md).

Together with the target-state, MD5 and SHA1 evidence, all 14 P09 statements now have strict comparison and six-kernel coverage. Zero original IDs closed, both ledgers retain their exact bytes and all jobs are terminal. The two Forward29 statements still require verified con-leche and con-ron. Final selected fresh verification, GitHub validation and Palomar delivery remain open. [Required statement manifest](../plans/PAPER_REQUIRED_STATEMENT_MANIFEST_20261117_v137.json).
