module
import all CryptoQUBO.LinuxSparseMergeRunsAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_merge_runs_compose {n : Nat}
    (input block tail suffix output : List (XagSparseTerm n))
    (hinput : input = block ++ tail)
    (hsuffix : xagSparseMergeRuns tail = suffix)
    (hblock : block.foldr xagSparseHead suffix = output) :
    xagSparseMergeRuns input = output := by
  exact (congrArg xagSparseMergeRuns hinput).trans
    ((linux_sparse_merge_runs_append block tail).trans
      ((congrArg (fun xs => block.foldr xagSparseHead xs) hsuffix).trans hblock))

#print axioms linux_sparse_merge_runs_compose

end CryptoQUBO
