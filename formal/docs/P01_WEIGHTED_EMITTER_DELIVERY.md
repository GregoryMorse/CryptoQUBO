# Weighted emitter: exact objective and witnesses

For a finite list of signed-integer clause occurrences with nonnegative integer weights, the mathematical emitter returns a finite named quadratic store and its constant offset. The input naming must cover the variables used by each clause, precisely the existing `CnfMaxSatPrimaryAvailable` premise. Repeated names retain their shared-variable meaning. There is no satisfiability premise.

Write `L(x)` for the original weighted sum of violated clause occurrences, evaluated through the supplied primary naming, and `Q(x,a)` for the complete returned energy with primary assignment `x` and auxiliary extension `a`. The accepted mathematical contracts compose as follows.

| Mathematical step | Exact accepted theorem |
| --- | --- |
| The returned coefficients and offset equal the proved finite source store | `current_cnf_maxsat_ordered_return_store` |
| Every assignment has returned energy at least the original occurrence-list cost | `current_cnf_maxsat_ordered_return_lower_bound` |
| The constructed common fresh witness attains the original occurrence-list cost | `current_cnf_maxsat_ordered_return_attains` |
| Prepared/normalized cost equals the original raw weighted cost | `current_cnf_maxsat_normalized_source_cost` |
| Splitting primary and auxiliary assignments gives the lower-bound/attainment contract | `current_cnf_maxsat_source_realizes_cost` |
| A full assignment minimizes energy exactly when it attains its primary cost and that primary cost is minimal | `current_cnf_maxsat_source_global_minimum` |

The first equality transports the source-store `RealizesCost` and global-minimum results to the returned store. The raw-cost identity then replaces every prepared cost with `L`. The lower bound holds for every auxiliary extension. The common fresh witness preserves the primary names while simultaneously attaining all weighted row costs; it does not require all clauses to be satisfiable. Consequently the attained minimum over auxiliaries is `L(x)`. A candidate `(x,a)` is a global energy minimizer exactly when `Q(x,a)=L(x)` and `L(x)` is minimal over the same primary assignment domain. A primary optimum alone does not say that every auxiliary extension minimizes.

The original occurrence-list cost includes empty families, empty clauses, zero weights, duplicate occurrences, signed/repeated literals and tautological rows. The normalization identity preserves those costs rather than replacing the optimization problem with satisfiability. Thus an UNSAT input with positive optimal violation cost still has exactly the same positive minimum in the emitted objective. All constant offsets and shared coefficient additions remain in the returned store.

The [six exact statements and their accepted evidence](../plans/P01_EXISTING_WEIGHTED_EMITTER_PROOF_EXPORT_20261117_v1.json) retain the complete domains and naming/counter definitions. These are mathematical finite-generator results. The imported historical implementation-oriented names do not add runtime, raw Python or AST requirements to the papers.

All six exact weighted-emitter statements passed strict independent comparison. The compared Solution export is the exact export already accepted by six native kernels. The Challenge derives the returned-store equality by composing the ordered fold results, then checks raw normalization, attainment, the lower bound and both optimality directions. Final selected fresh verification and GitHub remain open. [Comparison report](../reports/A01_P01_WEIGHTED_EMITTER_INDEPENDENT_v1.md), [six-kernel evidence](../reports/A01-P01-native-proof-results-v1.json).
