module
public import CryptoQUBO.AesBitLinear
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 30000
set_option maxHeartbeats 200000000
namespace CryptoQUBO

def aesFixedMulConstant (c : Fin 7) : AesByte :=
  ([1,2,3,9,11,13,14] : List AesByte).getD c.val 0

def aesFixedMulSupports (c : Fin 7) (i : Fin 8) : List (Fin 8) :=
  match c.val with
  | 0 => ([[0],[1],[2],[3],[4],[5],[6],[7]] : List (List (Fin 8))).getD i.val []
  | 1 => ([[7],[0,7],[1],[2,7],[3,7],[4],[5],[6]] : List (List (Fin 8))).getD i.val []
  | 2 => ([[0,7],[0,1,7],[1,2],[2,3,7],[3,4,7],[4,5],[5,6],[6,7]] : List (List (Fin 8))).getD i.val []
  | 3 => ([[0,5],[1,5,6],[2,6,7],[0,3,5,7],[1,4,5,6],[2,5,6,7],[3,6,7],[4,7]] : List (List (Fin 8))).getD i.val []
  | 4 => ([[0,5,7],[0,1,5,6,7],[1,2,6,7],[0,2,3,5],[1,3,4,5,6,7],[2,4,5,6,7],[3,5,6,7],[4,6,7]] : List (List (Fin 8))).getD i.val []
  | 5 => ([[0,5,6],[1,5,7],[0,2,6],[0,1,3,5,6,7],[1,2,4,5,7],[2,3,5,6],[3,4,6,7],[4,5,7]] : List (List (Fin 8))).getD i.val []
  | 6 => ([[5,6,7],[0,5],[0,1,6],[0,1,2,5,6],[1,2,3,5],[2,3,4,6],[3,4,5,7],[4,5,6]] : List (List (Fin 8))).getD i.val []
  | _ => []

theorem aes_fixed_multiplier_bit_certificate :
    ∀ c : Fin 7, ∀ a : AesByte, ∀ i : Fin 8,
      aesLsbAssignment (aesPolynomialMul (aesFixedMulConstant c) a) i=
        xagSupportParity (aesFixedMulSupports c i) (aesLsbAssignment a) := by
  decide +kernel

end CryptoQUBO
