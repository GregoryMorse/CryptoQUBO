module
public import CryptoQUBO.XagSparseNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_merge_runs_append {n : Nat}
    (as bs : List (XagSparseTerm n)) :
    xagSparseMergeRuns (as ++ bs) =
      as.foldr xagSparseHead (xagSparseMergeRuns bs) := by
  induction as with
  | nil => rfl
  | cons a as ih =>
      simp only [List.cons_append, xagSparseMergeRuns, List.foldr_cons, ih]

#print axioms linux_sparse_merge_runs_append

end CryptoQUBO
