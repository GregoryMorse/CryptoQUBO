# Modular addition and combined coefficient bounds

The selected mathematical contracts describe the algorithms and their finite layouts. They do not certify saved matrices, experimental runs or runtime implementations.

| Exact contracts | Scope and conclusion |
| --- | --- |
| `current_eq48_two_bit_carry_range`, `current_eq48_two_bit_carry_covers` | Two Boolean bits represent exactly every integer carry in `[0,3]`. |
| `corrected_eq48_full_modular_zero_iff` | For every radix `q>1`, word length `n` and four radix-digit inputs, existence of zero carry energy is equivalent to their sum modulo `q^n` equalling the output word. Both carry bits are existential; no terminal-carry-zero restriction is imposed. |
| `four_addition_full_qubo_zero_iff_manuscript_rows` | The actual four-input block QUBO has zero energy exactly when every manuscript carry row holds. |
| `four_addition_full_qubo_high_carry_linear` | A high carry has merged linear coefficient `4*(2^B*2^B + indicator(stage+1<blocks))`. Contributions from its outgoing and incoming rows add. |
| `four_addition_full_qubo_coefficient_lower_witness` | For positive block count, the final high-carry coordinate attains `2^(2*B+2)`. This is a lower witness, not a claim that the internal `+4` disappears. |
| `hash_four_input_uniform_sharp_maximum` | For four operands, two carry bits and at least two blocks, every diagonal is bounded by `D=2^(2*B+2)+4`, every sorted polynomial pair by `2D`, and an internal high carry attains `D`. |
| `hash_32_six_block_total_width`, `hash_32_one_block_total_width` | The six-block widths `[6,6,6,6,6,2]` and 32 one-bit blocks each total exactly 32. |
| `hash_32_six_block_sharp_maximum`, `hash_32_one_bit_blocks_sharp_maximum` | For arbitrary operand count `m` and positive carry width `k`, both compact layouts have all diagonals bounded by the corresponding budget, all sorted pairs bounded by twice that budget, and an attaining diagonal. |
| `md5_operation_constraints_relation`, `md5_operation_qubo_source_encodes` | For arbitrary MD5 operation with shift below 32 and arbitrary finite aliased primary wire maps, the actual composed constraints agree with the word relation and the QUBO encodes the source update, for either block-layout selection. |

The generic budget is `D(B,k)=2^(2*B+2*(k-1))+2^(2*(k-1))`, using natural subtraction as in the definition. The compact 32-bit statements instantiate `B=6` and `B=1`, respectively. Their primary dimensions are `(m+1)*32`, with `6*k` and `32*k` additional carry coordinates. These formulas describe the finite generator layout. Internal carry contributions are merged before estimating coefficients; operand count does not multiply the distinct-primary diagonal load.

The maximum convention matters: a symmetric matrix off-diagonal entry is half the polynomial's sorted-pair coefficient. Thus the diagonal bound `D`, pair bound `2D` and attaining diagonal establish the sharp symmetric-entry bound. They do not claim that every raw polynomial pair coefficient is bounded by `D`. The final-carry witness of the older four-addition polynomial remains distinct from the merged internal-carry sharp bound.

[The exact selected statements and evidence](../plans/CP049_EXISTING_MATHEMATICAL_PROOF_EXPORTS_20261117_v1.json) bind all 13 full contracts and all 61 actual imported mathematical modules to matching accepted evidence: 366 source/artifact pins, exact original types and allowed axioms, with ordinary owning-kernel checks reused. [The complete paragraph crosswalk](../plans/PAPER_MATH_CP049_FULL_CLAUSE_CROSSWALK_20261117_v1.json) preserves all mathematical and documentary clauses separately. Historical search observations, the caption/prose setting association, benchmark comparisons and qualitative expectations are not silently converted into theorems or parent closure.

The [native result](../reports/A01-CP049-native-proof-results-v1.json) records four proof exports and 24 kernel commands, all exit 0: Lean default, Lean paranoid, Lean4Lean, NanoDa and verified con-leche/con-ron for each export. Both verified C-family kernels explicitly use one worker. Strict permitted-axiom controls, exact export roots, tool binaries, all nine package revisions and closing guards are retained.

| Export | Selected roots | NanoDa declarations | Verified C-family declarations (each) |
| --- | ---: | ---: | ---: |
| carry | 3 | 2149 | 1901 |
| four-addition | 3 | 2413 | 2138 |
| layout-metrics | 5 | 2120 | 1921 |
| md5-operation | 2 | 3616 | 3275 |

NanoDa reported zero typechecker errors and one retained nonfatal `Unable to print axioms` diagnostic for each export. An initial collector path-field lookup failed with exit 1; correcting that metadata lookup required no proof-command rerun. This failure and correction are recorded explicitly. No new theorem, original parent closure, Challenge/Comparator result, final fresh verification or whole-paper completion is claimed. Historical ledgers and proof statuses are unchanged.
