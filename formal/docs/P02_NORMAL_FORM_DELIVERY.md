# Normal-form constructions: mathematical delivery

The accepted construction assigns a reifier bit to every row, compiles each row's signed literals and Boolean gate, adds an outer assertion, and existentially projects the row markers and internal auxiliaries. The row constraints force the marker to equal the row's Boolean value; the outer assertion then gives the original formula. The generic theorem proves nonnegativity for every auxiliary assignment and existence of a zero witness exactly for satisfying primary inputs. Rows may be empty and may repeat variables or literals; no distinct-variable or positive-size premise is added.

Let `k` be the number of rows, `ell_i` their lengths and `registerWidth` the existing binary-register width. Counts use Lean natural subtraction/division and `Nat.log2`, including their zero cases.

| Form | Outer / inner Boolean operations | Auxiliary count of this construction |
| --- | --- | --- |
| CNF | AND / OR | `k + sum_i log2(ell_i)` |
| DNF | OR / AND | `k + log2(k-1) + sum_i log2(ell_i)` |
| ANF | XOR / AND | `k + registerWidth((k-1)/2) + sum_i log2(ell_i)` |
| PES | AND / XOR | `k + sum_i registerWidth(ell_i/2)` |

Each row has its exact `*_reifier_compiler_encodes` and `*_reifier_auxiliary_count` theorem. These are counts for the named construction. Empty conjunction has value true; empty disjunction and empty parity have value false, as recorded in the existing general development.

The ninth selected theorem, `current_nf_eq29_compiled_encodes`, instantiates the same compiler for the original three signed Eq29 clauses, preserving the original Boolean triple and clause expression. The separate existing zero-auxiliary Eq29 polynomial remains a different accepted encoding; its auxiliary count is not substituted for this reifier construction's count.

[Exact nine statements and reused acceptance evidence](../plans/P02_EXISTING_NORMAL_FORM_PROOF_EXPORT_20261117_v1.json) bind both original proof owners and all33 actual imported project mathematical modules to matching accepted sources/artifacts. The [new native proof record](../reports/A01-P02-native-proof-results-v1.json) binds one exact export, the three permitted axioms and actual exit0 results for Lean default, Lean paranoid, Lean4Lean, NanoDa and verified con-leche/con-ron with four workers. NanoDa checked2921 declarations with zero typechecker errors and one retained nonfatal `Unable to print axioms` diagnostic. The strict axiom allowlist, actual export axiom declarations and reused ordinary exact audits are explicit.

All nine exact statements passed strict independent comparison. The Challenge uses the fixed row markers and the generic layout count, with a separate instantiation for the signed Eq. 29 clauses. The comparison reused the exact Solution export that passed all six native kernels. Final selected fresh verification and GitHub remain open. [Independent comparisons](../reports/A01_P02_NORMAL_FORMS_INDEPENDENT_v1.md).
