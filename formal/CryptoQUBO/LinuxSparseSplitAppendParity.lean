module
public import CryptoQUBO.XagSparseNormalization
import all CryptoQUBO.LinuxSparseSplitAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_split_append_parity {n : Nat}
    (as bs : List (XagSparseTerm n)) :
    xagSparseSplit (as ++ bs) =
      if as.length % 2 = 0 then
        ((xagSparseSplit as).1 ++ (xagSparseSplit bs).1,
         (xagSparseSplit as).2 ++ (xagSparseSplit bs).2)
      else
        ((xagSparseSplit as).1 ++ (xagSparseSplit bs).2,
         (xagSparseSplit as).2 ++ (xagSparseSplit bs).1) := by
  by_cases h : as.length % 2 = 0
  · simpa only [h, ite_true] using linux_sparse_split_append_even as bs h
  · cases as with
    | nil => simp at h
    | cons x xs =>
        have hx : xs.length % 2 = 0 := by
          simp only [List.length_cons] at h
          omega
        simp only [ite_eq_right h, List.cons_append, xagSparseSplit]
        rw [linux_sparse_split_append_even xs bs hx]

#print axioms linux_sparse_split_append_parity

end CryptoQUBO
