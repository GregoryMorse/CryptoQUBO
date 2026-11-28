module
public import CryptoQUBO.AesRoundWires
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSourceInverseRoundSubWires (i : Fin 256) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 3 ⟨i.val,hi⟩
  else aesRoundStateIndex 0 ⟨i.val-128,by have h := i.isLt; omega⟩

def aesSourceInverseRoundMixWires (i : Fin 256) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 4 ⟨i.val,hi⟩
  else aesRoundStateIndex 3 (aesShiftRowsBitIndex ⟨i.val-128,by have h := i.isLt; omega⟩)

def aesSourceInverseRoundAddWires (i : Fin 384) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 2 ⟨i.val,hi⟩
  else if hk : i.val<256 then aesRoundStateIndex 1 ⟨i.val-128,by omega⟩
  else aesRoundStateIndex 4 ⟨i.val-256,by have h := i.isLt; omega⟩

theorem aes_source_inverse_round_sub_wires_slice (states : Assignment 640) :
    (fun i => states (aesSourceInverseRoundSubWires i))=
      joinAssignment (aesRoundStateSlice states 3) (aesRoundStateSlice states 0) := by
  funext i
  by_cases hi : i.val<128
  · simp only [aesSourceInverseRoundSubWires,joinAssignment,dite_eq_left hi,aesRoundStateSlice]
  · simp only [aesSourceInverseRoundSubWires,joinAssignment,dite_eq_right hi,aesRoundStateSlice]

theorem aes_source_inverse_round_mix_wires_slice (states : Assignment 640) :
    (fun i => states (aesSourceInverseRoundMixWires i))=
      joinAssignment (aesRoundStateSlice states 4)
        (aesShiftRowsLsb (aesRoundStateSlice states 3)) := by
  funext i
  by_cases hi : i.val<128
  · simp only [aesSourceInverseRoundMixWires,joinAssignment,dite_eq_left hi,
      aesRoundStateSlice,aesShiftRowsLsb]
  · simp only [aesSourceInverseRoundMixWires,joinAssignment,dite_eq_right hi,
      aesRoundStateSlice,aesShiftRowsLsb]

theorem aes_source_inverse_round_add_wires_slice (states : Assignment 640) :
    (fun i => states (aesSourceInverseRoundAddWires i))=
      joinAssignment (joinAssignment (aesRoundStateSlice states 2)
        (aesRoundStateSlice states 1)) (aesRoundStateSlice states 4) := by
  funext i
  by_cases hi : i.val<128
  · have hk : i.val<256 := by omega
    simp only [aesSourceInverseRoundAddWires,joinAssignment,dite_eq_left hk,
      dite_eq_left hi,aesRoundStateSlice]
  · by_cases hk : i.val<256
    · simp only [aesSourceInverseRoundAddWires,dite_eq_right hi,joinAssignment,
        dite_eq_left hk,aesRoundStateSlice]
    · simp only [aesSourceInverseRoundAddWires,dite_eq_right hi,joinAssignment,
        dite_eq_right hk,aesRoundStateSlice]

end CryptoQUBO
