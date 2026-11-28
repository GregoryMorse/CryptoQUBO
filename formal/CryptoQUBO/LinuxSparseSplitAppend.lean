module
public import CryptoQUBO.XagSparseNormalization
public import Mathlib.Data.List.Induction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

private theorem linux_sparse_split_append_even {n : Nat}
    (as bs : List (XagSparseTerm n)) (heven : as.length % 2 = 0) :
    xagSparseSplit (as ++ bs) =
      ((xagSparseSplit as).1 ++ (xagSparseSplit bs).1,
       (xagSparseSplit as).2 ++ (xagSparseSplit bs).2) := by
  induction as using List.twoStepInduction generalizing bs with
  | nil => rfl
  | singleton x => simp at heven
  | cons_cons x y xs ih _ =>
      have hx : xs.length % 2 = 0 := by
        simp only [List.length_cons] at heven
        omega
      exact congrArg
        (fun p : List (XagSparseTerm n) × List (XagSparseTerm n) =>
          (x :: p.1, y :: p.2)) (ih bs hx)

#print axioms linux_sparse_split_append_even

end CryptoQUBO
