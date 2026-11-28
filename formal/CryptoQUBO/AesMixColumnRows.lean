module
public import CryptoQUBO.XagLinearRows
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 50000
set_option maxHeartbeats 200000000
namespace CryptoQUBO

def aesMixForwardSourceRows (i : Fin 32) : List (Fin 32) :=
  ([[7,8,15,16,24],[0,7,8,9,15,17,25],[1,9,10,18,26],[2,7,10,11,15,19,27],[3,7,11,12,15,20,28],[4,12,13,21,29],[5,13,14,22,30],[6,14,15,23,31],[0,15,16,23,24],[1,8,15,16,17,23,25],[2,9,17,18,26],[3,10,15,18,19,23,27],[4,11,15,19,20,23,28],[5,12,20,21,29],[6,13,21,22,30],[7,14,22,23,31],[0,8,23,24,31],[1,9,16,23,24,25,31],[2,10,17,25,26],[3,11,18,23,26,27,31],[4,12,19,23,27,28,31],[5,13,20,28,29],[6,14,21,29,30],[7,15,22,30,31],[0,7,8,16,31],[0,1,7,9,17,24,31],[1,2,10,18,25],[2,3,7,11,19,26,31],[3,4,7,12,20,27,31],[4,5,13,21,28],[5,6,14,22,29],[6,7,15,23,30]] : List (List (Fin 32))).getD i.val []

def aesMixInverseSourceRows (i : Fin 32) : List (Fin 32) :=
  ([[5,6,7,8,13,15,16,21,22,24,29],[0,5,8,9,13,14,15,17,21,23,25,29,30],[0,1,6,9,10,14,15,16,18,22,26,30,31],[0,1,2,5,6,8,10,11,13,16,17,19,21,22,23,24,27,29,31],[1,2,3,5,9,11,12,13,14,15,17,18,20,21,23,25,28,29,30],[2,3,4,6,10,12,13,14,15,18,19,21,22,26,29,30,31],[3,4,5,7,11,13,14,15,19,20,22,23,27,30,31],[4,5,6,12,14,15,20,21,23,28,31],[0,5,13,14,15,16,21,23,24,29,30],[1,5,6,8,13,16,17,21,22,23,25,29,31],[2,6,7,8,9,14,17,18,22,23,24,26,30],[0,3,5,7,8,9,10,13,14,16,18,19,21,24,25,27,29,30,31],[1,4,5,6,9,10,11,13,17,19,20,21,22,23,25,26,28,29,31],[2,5,6,7,10,11,12,14,18,20,21,22,23,26,27,29,30],[3,6,7,11,12,13,15,19,21,22,23,27,28,30,31],[4,7,12,13,14,20,22,23,28,29,31],[0,5,6,8,13,21,22,23,24,29,31],[1,5,7,9,13,14,16,21,24,25,29,30,31],[0,2,6,10,14,15,16,17,22,25,26,30,31],[0,1,3,5,6,7,8,11,13,15,16,17,18,21,22,24,26,27,29],[1,2,4,5,7,9,12,13,14,17,18,19,21,25,27,28,29,30,31],[2,3,5,6,10,13,14,15,18,19,20,22,26,28,29,30,31],[3,4,6,7,11,14,15,19,20,21,23,27,29,30,31],[4,5,7,12,15,20,21,22,28,30,31],[0,5,7,8,13,14,16,21,29,30,31],[0,1,5,6,7,9,13,15,17,21,22,24,29],[1,2,6,7,8,10,14,18,22,23,24,25,30],[0,2,3,5,8,9,11,13,14,15,16,19,21,23,24,25,26,29,30],[1,3,4,5,6,7,9,10,12,13,15,17,20,21,22,25,26,27,29],[2,4,5,6,7,10,11,13,14,18,21,22,23,26,27,28,30],[3,5,6,7,11,12,14,15,19,22,23,27,28,29,31],[4,6,7,12,13,15,20,23,28,29,30]] : List (List (Fin 32))).getD i.val []

theorem aes_mixcolumn_inverse_forward_coefficients :
    ∀ i j : Fin 32,
      xagAffineLinear (xagSupportAffine
        (xagComposeSupportRows aesMixForwardSourceRows (aesMixInverseSourceRows i))) j%2=
          xagAffineLinear (xagSupportAffine [i]) j%2 := by
  decide +kernel

theorem aes_mixcolumn_forward_inverse_coefficients :
    ∀ i j : Fin 32,
      xagAffineLinear (xagSupportAffine
        (xagComposeSupportRows aesMixInverseSourceRows (aesMixForwardSourceRows i))) j%2=
          xagAffineLinear (xagSupportAffine [i]) j%2 := by
  decide +kernel

theorem aes_mixcolumn_inverse_forward (z : Assignment 32) :
    xagApplyLinearRows aesMixInverseSourceRows
      (xagApplyLinearRows aesMixForwardSourceRows z)=z :=
  xag_linear_rows_inverse _ _ aes_mixcolumn_inverse_forward_coefficients z

theorem aes_mixcolumn_forward_inverse (z : Assignment 32) :
    xagApplyLinearRows aesMixForwardSourceRows
      (xagApplyLinearRows aesMixInverseSourceRows z)=z :=
  xag_linear_rows_inverse _ _ aes_mixcolumn_forward_inverse_coefficients z

theorem aes_mixcolumn_reverse_equations (x y : Assignment 32) :
    (∀ i, xagSupportParity (aesMixForwardSourceRows i) y=x i) ↔
      y=xagApplyLinearRows aesMixInverseSourceRows x := by
  constructor
  · intro h
    have he : xagApplyLinearRows aesMixForwardSourceRows y=x := funext h
    have hi := congrArg (xagApplyLinearRows aesMixInverseSourceRows) he
    rw [aes_mixcolumn_inverse_forward] at hi
    exact hi
  · intro h
    rw [h]
    intro i
    exact congrFun (aes_mixcolumn_forward_inverse x) i

theorem aes_mixcolumn_forward_basis_zero_iff (rows : Assignment 32) :
    (∀ i, xagSupportParity (aesMixForwardSourceRows i) rows=false) ↔
      (∀ i, rows i=false) := by
  constructor
  · intro h
    have he : xagApplyLinearRows aesMixForwardSourceRows rows=(fun _ => false) :=
      funext h
    have hi := congrArg (xagApplyLinearRows aesMixInverseSourceRows) he
    rw [aes_mixcolumn_inverse_forward,xag_linear_rows_zero] at hi
    exact fun i => congrFun hi i
  · intro h
    have he : rows=(fun _ => false) := funext h
    rw [he]
    intro i
    exact xag_support_zero_assignment _

def aesMixInverseRawResidualRows (i : Fin 32) : List (Fin 64) :=
  (aesMixInverseSourceRows i).map (inputIndex 32 32) ++ [auxIndex 32 32 i]

def aesMixReverseResidualRows (i : Fin 32) : List (Fin 64) :=
  [inputIndex 32 32 i] ++ (aesMixForwardSourceRows i).map (auxIndex 32 32)

theorem aes_mixcolumn_reverse_residual_coefficients :
    ∀ i : Fin 32, ∀ j : Fin 64,
      xagAffineLinear (xagSupportAffine
        (xagComposeSupportRows aesMixInverseRawResidualRows (aesMixForwardSourceRows i))) j%2=
          xagAffineLinear (xagSupportAffine (aesMixReverseResidualRows i)) j%2 := by
  decide +kernel

theorem aes_mixcolumn_reverse_residual_parity (i : Fin 32) (z : Assignment 64) :
    xagSupportParity (aesMixReverseResidualRows i) z=
      xagSupportParity (aesMixForwardSourceRows i)
        (fun j => xagSupportParity (aesMixInverseRawResidualRows j) z) := by
  rw [← xag_support_row_composition_parity]
  exact (xag_support_mod_two_congr _ _
    (aes_mixcolumn_reverse_residual_coefficients i) z).symm

theorem aes_mixcolumn_reverse_expanded_zero_iff (z : Assignment 64) :
    (∀ i, xagSupportParity (aesMixReverseResidualRows i) z=false) ↔
      (∀ i, xagSupportParity (aesMixInverseRawResidualRows i) z=false) := by
  simp only [aes_mixcolumn_reverse_residual_parity]
  exact aes_mixcolumn_forward_basis_zero_iff _

end CryptoQUBO
