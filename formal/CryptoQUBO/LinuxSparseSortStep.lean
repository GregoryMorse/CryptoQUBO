module
public import CryptoQUBO.XagSparseNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_sort_step {n : Nat} (fuel : Nat)
    (ts left right : List (XagSparseTerm n)) (hlength : 2 ≤ ts.length)
    (hsplit : xagSparseSplit ts = (left, right)) :
    xagSparseSortFuel (fuel + 1) ts =
      xagSparseMergeFuel
        ((xagSparseSortFuel fuel left).length +
         (xagSparseSortFuel fuel right).length)
        (xagSparseSortFuel fuel left) (xagSparseSortFuel fuel right) := by
  cases ts with
  | nil => simp at hlength
  | cons a ts =>
      cases ts with
      | nil => simp at hlength
      | cons b ts => simp only [xagSparseSortFuel, hsplit]

#print axioms linux_sparse_sort_step

end CryptoQUBO
