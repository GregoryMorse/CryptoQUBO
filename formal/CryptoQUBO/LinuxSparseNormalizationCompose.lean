module
public import CryptoQUBO.XagSparseNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_normalization_compose {n : Nat}
    (terms : List (QTerm n)) (mapped sorted canonical : List (XagSparseTerm n))
    (fuel : Nat)
    (hmap : terms.map xagSparseOfTerm = mapped)
    (hlength : mapped.length = fuel)
    (hsort : xagSparseSortFuel fuel mapped = sorted)
    (hruns : xagSparseMergeRuns sorted = canonical) :
    xagNormalizeSparseTerms terms = canonical := by
  exact (congrArg (fun xs => xagSparseMergeRuns (xagSparseSort xs)) hmap).trans
    ((congrArg xagSparseMergeRuns
      ((congrArg (fun k => xagSparseSortFuel k mapped) hlength).trans hsort)).trans hruns)

#print axioms linux_sparse_normalization_compose

end CryptoQUBO
