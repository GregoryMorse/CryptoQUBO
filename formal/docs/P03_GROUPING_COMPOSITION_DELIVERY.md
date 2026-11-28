# Conceptual grouping and normal-form composition

The existing construction compiles a finite signed Boolean expression into a fixed QUBO. Each internal output wire has one consistent valuation, jointly shared by its parent and children. The encoding theorem proves nonnegative energy for all assignments and an existential zero witness exactly when the designated output equals the expression value. Inputs may alias each other or the output; no distinctness or nonempty-expression premise is added.

The five selected exact contracts are:

| Contract | Mathematical content |
| --- | --- |
| `grouping_traversal_qubo_encodes` | Every `CurrentGroupingExpr n`, arbitrary finite primary wire map and output: the QUBO encodes equality of the output with expression evaluation. |
| `grouping_normal_form_qubo_encodes` | Every finite signed row family and outer/inner Boolean gate pair: the simplified grouping expression encodes the corresponding normal-form value. |
| `capped_normal_form_qubo_encodes` | For every cap at least three, the fixed capped construction encodes assertion of that normal-form value. |
| `capped_parity_widths_bounded` | Every emitted parity width is at most the cap, including boundary input weights. |
| `capped_parity_compile_totality` | Compilation succeeds exactly when no cap is requested, or a cap is supplied and the row already fits or the cap is at least three. |

CNF, DNF, ANF and PES use gate pairs (AND,OR), (OR,AND), (XOR,AND) and (AND,XOR). Empty rows, signed and repeated literals, true constants, offsets and the full finite auxiliary domains remain part of the accepted construction. The family encoding gives a joint witness for shared intermediate markers; separate witnesses for incompatible local outputs are insufficient.

For an active parity split, the first clause includes the fresh signed marker and has width exactly `limit`; the residual includes that same marker and has weight `weight-limit+2`. Caps at least three make progress. Caps below three explicitly reject a row that requires splitting; already fitting rows remain allowed. This convention counts the marker in the clause width. It is distinct from the supplemental circuit fan-in convention that excludes a gate's output. The proof does not equate those constructions or assert that the commented manuscript cap pseudocode is printed text.

[The accepted complete-parent mapping](../plans/PAPER_MATH_P03_EXISTING_ACCEPTED_PARENT_CORRECTION_20261117_v1.json) retains the manuscript correspondence and accepted full-original CURRENT-W05 receipt. No new parent proof was needed. [The exact preparation record](../plans/P03_EXISTING_GROUPING_PROOF_EXPORT_20261117_v1.json) matches all 79 actual imported mathematical modules and 474 source/artifact pins to the two existing standard-module receipts. Exact allowed-axiom and owning-kernel evidence was reused without replay.

[The native record](../reports/A01-P03-native-proof-results-v1.json) records one export and six kernel commands, all exit 0: Lean default, Lean paranoid, Lean4Lean, NanoDa and verified con-leche/con-ron. NanoDa checked 3,520 declarations with zero typechecker errors and one retained nonfatal `Unable to print axioms` diagnostic. Both C-family checks explicitly used one worker and accepted 3,157 declarations. Exact tools, all nine package revisions, the strict three-axiom allowlist and closing guards are retained.

Strict Comparator accepted all five exact statements on the same six-kernel Solution export. The alternate grouped proof retains the shared constraint definition and binds its traversal dependency to the alternate traversal proof. The width bound follows directly by strong induction on the split recurrence. Final fresh verification and whole-paper acceptance remain open. Zero original IDs closed, and both ledgers retain their previous statuses. [Independent comparison](../reports/A01_P03_COMPOSITION_INDEPENDENT_v1.md).
