module
public import CryptoQUBO.QuboRowEncoding
public import CryptoQUBO.AesMixColumnRows
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 50000
set_option maxHeartbeats 200000000
namespace CryptoQUBO

def aesMixForwardPaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[7, 8, 15, 16, 24, 0, 0], [0, 7, 8, 9, 15, 17, 25], [1, 9, 10, 18, 26, 0, 0], [2, 7, 10, 11, 15, 19, 27], [3, 7, 11, 12, 15, 20, 28], [4, 12, 13, 21, 29, 0, 0], [5, 13, 14, 22, 30, 0, 0], [6, 14, 15, 23, 31, 0, 0], [0, 15, 16, 23, 24, 0, 0], [1, 8, 15, 16, 17, 23, 25], [2, 9, 17, 18, 26, 0, 0], [3, 10, 15, 18, 19, 23, 27], [4, 11, 15, 19, 20, 23, 28], [5, 12, 20, 21, 29, 0, 0], [6, 13, 21, 22, 30, 0, 0], [7, 14, 22, 23, 31, 0, 0], [0, 8, 23, 24, 31, 0, 0], [1, 9, 16, 23, 24, 25, 31], [2, 10, 17, 25, 26, 0, 0], [3, 11, 18, 23, 26, 27, 31], [4, 12, 19, 23, 27, 28, 31], [5, 13, 20, 28, 29, 0, 0], [6, 14, 21, 29, 30, 0, 0], [7, 15, 22, 30, 31, 0, 0], [0, 7, 8, 16, 31, 0, 0], [0, 1, 7, 9, 17, 24, 31], [1, 2, 10, 18, 25, 0, 0], [2, 3, 7, 11, 19, 26, 31], [3, 4, 7, 12, 20, 27, 31], [4, 5, 13, 21, 28, 0, 0], [5, 6, 14, 22, 29, 0, 0], [6, 7, 15, 23, 30, 0, 0]] : List (List (Fin 32))).getD row.val []

def aesMixForwardPaddedInput (row : Fin 32) (j : Fin 7) : Fin 32 :=
  (aesMixForwardPaddedRows row).getD j.val 0

theorem aes_mixcolumn_forward_padding_enumeration :
    ∀ row : Fin 32,
      (List.finRange 7).map (aesMixForwardPaddedInput row)=aesMixForwardPaddedRows row := by
  decide +kernel

theorem aes_mixcolumn_forward_padding_coefficients :
    ∀ row bit : Fin 32,
      xagAffineLinear (xagSupportAffine (aesMixForwardPaddedRows row)) bit%2=
        xagAffineLinear (xagSupportAffine (aesMixForwardSourceRows row)) bit%2 := by
  decide +kernel

theorem aes_mixcolumn_forward_padding_parity (row : Fin 32) (x : Assignment 32) :
    parity 7 (fun j => x (aesMixForwardPaddedInput row j))=
      xagSupportParity (aesMixForwardSourceRows row) x := by
  calc
    parity 7 (fun j => x (aesMixForwardPaddedInput row j)) =
        xagSupportParity (List.finRange 7) (fun j => x (aesMixForwardPaddedInput row j)) :=
      (xag_support_fin_range_parity _ _).symm
    _ = xagSupportParity ((List.finRange 7).map (aesMixForwardPaddedInput row)) x :=
      (xag_support_reindex _ _ _).symm
    _ = xagSupportParity (aesMixForwardPaddedRows row) x :=
      congrArg (fun support => xagSupportParity support x)
        (aes_mixcolumn_forward_padding_enumeration row)
    _ = xagSupportParity (aesMixForwardSourceRows row) x :=
      xag_support_mod_two_congr _ _ (aes_mixcolumn_forward_padding_coefficients row) x

def aesMixInversePaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[5, 6, 7, 8, 13, 15, 16, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 8, 9, 13, 14, 15, 17, 21, 23, 25, 29, 30, 0, 0, 0, 0, 0, 0], [0, 1, 6, 9, 10, 14, 15, 16, 18, 22, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 2, 5, 6, 8, 10, 11, 13, 16, 17, 19, 21, 22, 23, 24, 27, 29, 31], [1, 2, 3, 5, 9, 11, 12, 13, 14, 15, 17, 18, 20, 21, 23, 25, 28, 29, 30], [2, 3, 4, 6, 10, 12, 13, 14, 15, 18, 19, 21, 22, 26, 29, 30, 31, 0, 0], [3, 4, 5, 7, 11, 13, 14, 15, 19, 20, 22, 23, 27, 30, 31, 0, 0, 0, 0], [4, 5, 6, 12, 14, 15, 20, 21, 23, 28, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 13, 14, 15, 16, 21, 23, 24, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 6, 8, 13, 16, 17, 21, 22, 23, 25, 29, 31, 0, 0, 0, 0, 0, 0], [2, 6, 7, 8, 9, 14, 17, 18, 22, 23, 24, 26, 30, 0, 0, 0, 0, 0, 0], [0, 3, 5, 7, 8, 9, 10, 13, 14, 16, 18, 19, 21, 24, 25, 27, 29, 30, 31], [1, 4, 5, 6, 9, 10, 11, 13, 17, 19, 20, 21, 22, 23, 25, 26, 28, 29, 31], [2, 5, 6, 7, 10, 11, 12, 14, 18, 20, 21, 22, 23, 26, 27, 29, 30, 0, 0], [3, 6, 7, 11, 12, 13, 15, 19, 21, 22, 23, 27, 28, 30, 31, 0, 0, 0, 0], [4, 7, 12, 13, 14, 20, 22, 23, 28, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 6, 8, 13, 21, 22, 23, 24, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 7, 9, 13, 14, 16, 21, 24, 25, 29, 30, 31, 0, 0, 0, 0, 0, 0], [0, 2, 6, 10, 14, 15, 16, 17, 22, 25, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 3, 5, 6, 7, 8, 11, 13, 15, 16, 17, 18, 21, 22, 24, 26, 27, 29], [1, 2, 4, 5, 7, 9, 12, 13, 14, 17, 18, 19, 21, 25, 27, 28, 29, 30, 31], [2, 3, 5, 6, 10, 13, 14, 15, 18, 19, 20, 22, 26, 28, 29, 30, 31, 0, 0], [3, 4, 6, 7, 11, 14, 15, 19, 20, 21, 23, 27, 29, 30, 31, 0, 0, 0, 0], [4, 5, 7, 12, 15, 20, 21, 22, 28, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 7, 8, 13, 14, 16, 21, 29, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 1, 5, 6, 7, 9, 13, 15, 17, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0], [1, 2, 6, 7, 8, 10, 14, 18, 22, 23, 24, 25, 30, 0, 0, 0, 0, 0, 0], [0, 2, 3, 5, 8, 9, 11, 13, 14, 15, 16, 19, 21, 23, 24, 25, 26, 29, 30], [1, 3, 4, 5, 6, 7, 9, 10, 12, 13, 15, 17, 20, 21, 22, 25, 26, 27, 29], [2, 4, 5, 6, 7, 10, 11, 13, 14, 18, 21, 22, 23, 26, 27, 28, 30, 0, 0], [3, 5, 6, 7, 11, 12, 14, 15, 19, 22, 23, 27, 28, 29, 31, 0, 0, 0, 0], [4, 6, 7, 12, 13, 15, 20, 23, 28, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0]] : List (List (Fin 32))).getD row.val []

def aesMixInversePaddedInput (row : Fin 32) (j : Fin 19) : Fin 32 :=
  (aesMixInversePaddedRows row).getD j.val 0

theorem aes_mixcolumn_inverse_padding_enumeration :
    ∀ row : Fin 32,
      (List.finRange 19).map (aesMixInversePaddedInput row)=aesMixInversePaddedRows row := by
  decide +kernel

theorem aes_mixcolumn_inverse_padding_coefficients :
    ∀ row bit : Fin 32,
      xagAffineLinear (xagSupportAffine (aesMixInversePaddedRows row)) bit%2=
        xagAffineLinear (xagSupportAffine (aesMixInverseSourceRows row)) bit%2 := by
  decide +kernel

theorem aes_mixcolumn_inverse_padding_parity (row : Fin 32) (x : Assignment 32) :
    parity 19 (fun j => x (aesMixInversePaddedInput row j))=
      xagSupportParity (aesMixInverseSourceRows row) x := by
  calc
    parity 19 (fun j => x (aesMixInversePaddedInput row j)) =
        xagSupportParity (List.finRange 19) (fun j => x (aesMixInversePaddedInput row j)) :=
      (xag_support_fin_range_parity _ _).symm
    _ = xagSupportParity ((List.finRange 19).map (aesMixInversePaddedInput row)) x :=
      (xag_support_reindex _ _ _).symm
    _ = xagSupportParity (aesMixInversePaddedRows row) x :=
      congrArg (fun support => xagSupportParity support x)
        (aes_mixcolumn_inverse_padding_enumeration row)
    _ = xagSupportParity (aesMixInverseSourceRows row) x :=
      xag_support_mod_two_congr _ _ (aes_mixcolumn_inverse_padding_coefficients row) x

end CryptoQUBO
