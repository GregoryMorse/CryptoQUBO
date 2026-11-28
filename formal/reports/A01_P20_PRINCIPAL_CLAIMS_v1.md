# P20 principal coefficient statements

The local Challenge fits in **984 lines and 96,074 bytes**. It presents the
following four propositions for every AES-128, AES-192 and AES-256 key size.
All four use the same selected inverse-cipher QUBO, including its key-schedule
variants, round layout, auxiliary dimension and merged coefficients.
[Challenge](../CryptoQUBO/Palomar/P20PrincipalClaimsChallenge.lean) ·
[Solution](../CryptoQUBO/Palomar/P20PrincipalClaimsSolution.lean) ·
[Comparator configuration](../comparator-p20-principal-claims-v1.json).

| Compared proposition | Exact claim |
|---|---|
| `p20DiagonalBound` | Every absolute diagonal coefficient is at most 234,808. |
| `p20DiagonalMaximum` | The bound holds and a diagonal equals positive 234,808. |
| `p20SymmetricMaximum` | Every doubled symmetric entry has magnitude at most 469,616, with positive diagonal attainment. |
| `p20DirectMetrics` | The diagonal bound, the ascending-pair bound of 442,614, the doubled symmetric bound and its positive attainment all hold. |

`p20_exact_principal_statements` fixes the four definition bodies by equality
to their quantified claims on the concrete generator. The Solution checks each
proposition against the corresponding unchanged unconditional theorem. The strict
comparison matched the new binding theorem, all four definitions, 295 project
values and 231 supporting proof types. Lean and NanoDa Comparator, both owning
kernels and the axiom audits passed. The Solution's 455 actual project imports
match the accepted source and compiled evidence. [Exact original names, types
and actual terminals](a01-2407-p20-principal-claims-v1.json) ·
[Unconditional proofs and premise checks](A01_INVERSE34_METRIC_COMPOSITION_v1.md).

The first Solution export exited 1 when the temporary package prefix hid an
existing import. Exporting from the installed project search path succeeded.
The combined import trace reached the memory guard. Separate traces succeeded
and resolved the same imports as the previous metric packet.

Use this candidate alongside the staged delivery inputs. The compared theorem
binds the principal propositions. The unconditional proof terms remain in
Solution with the saved independent checks. Protected acceptance of that
placement, confirmed human metadata, the eligible public SHA and same-SHA
GitHub remain open. The older package retains 62 exact local statements, 57
direct capped placements and five composed placements pending protected
acceptance. This delivery work closes zero original ledger IDs.
[Staged snapshot and CI inputs](../plans/PUBLIC_SNAPSHOT_INPUTS_20261126.md) ·
[Older local package](a01-2402-older-validation-package-v1.json) ·
[Palomar submission standard](https://github.com/PalomarRegistry/PalomarPolicy/blob/main/CONTRIBUTING.md#23-comparator-configuration).
