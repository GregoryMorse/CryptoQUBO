module
public import CryptoQUBO.QuboSharedComposition
public import CryptoQUBO.AesCipherBits
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesRoundStateIndex (slot : Fin 5) (i : Fin 128) : Fin 640 :=
  ⟨128*slot.val+i.val,by have hs := slot.isLt; have hi := i.isLt; omega⟩

def aesRoundStateSlot (i : Fin 640) : Fin 5 :=
  ⟨i.val/128,by have hi := i.isLt; omega⟩

def aesRoundStateBit (i : Fin 640) : Fin 128 :=
  ⟨i.val%128,Nat.mod_lt _ (by decide)⟩

theorem aes_round_state_slot_index (slot : Fin 5) (i : Fin 128) :
    aesRoundStateSlot (aesRoundStateIndex slot i)=slot := by
  apply Fin.ext
  simp only [aesRoundStateSlot,aesRoundStateIndex,Fin.val_mk]
  have hi := i.isLt
  omega

theorem aes_round_state_bit_index (slot : Fin 5) (i : Fin 128) :
    aesRoundStateBit (aesRoundStateIndex slot i)=i := by
  apply Fin.ext
  simp only [aesRoundStateBit,aesRoundStateIndex,Fin.val_mk]
  have hi := i.isLt
  omega

theorem aes_round_state_index_coordinates (i : Fin 640) :
    aesRoundStateIndex (aesRoundStateSlot i) (aesRoundStateBit i)=i := by
  apply Fin.ext
  simp only [aesRoundStateIndex,aesRoundStateSlot,aesRoundStateBit,Fin.val_mk]
  omega

def aesRoundStatePack (states : Fin 5 → Assignment 128) : Assignment 640 :=
  fun i => states (aesRoundStateSlot i) (aesRoundStateBit i)

def aesRoundStateSlice (states : Assignment 640) (slot : Fin 5) : Assignment 128 :=
  fun i => states (aesRoundStateIndex slot i)

theorem aes_round_state_slice_pack (states : Fin 5 → Assignment 128) (slot : Fin 5) :
    aesRoundStateSlice (aesRoundStatePack states) slot=states slot := by
  funext i
  simp only [aesRoundStateSlice,aesRoundStatePack,
    aes_round_state_slot_index,aes_round_state_bit_index]

theorem aes_round_state_pack_slice (states : Assignment 640) :
    aesRoundStatePack (aesRoundStateSlice states)=states := by
  funext i
  simp only [aesRoundStatePack,aesRoundStateSlice,aes_round_state_index_coordinates]

def aesShiftRowsBitIndex (i : Fin 128) : Fin 128 :=
  aesRectBitIndex
    (aesShiftColumnIndex (aesRectColumn (n:=4) i) (aesRectRow (n:=4) i))
    (aesRectRow (n:=4) i) (aesRectBit (n:=4) i)

def aesShiftRowsLsb (state : Assignment 128) : Assignment 128 :=
  fun i => state (aesShiftRowsBitIndex i)

theorem aes_rect_lsb_shift_rows (state : AesState) :
    aesShiftRowsLsb (aesRectLsbAssignment state)=
      aesRectLsbAssignment (aesShiftRowsReference state) := by
  funext i
  exact aes_rect_lsb_at state
    (aesShiftColumnIndex (aesRectColumn (n:=4) i) (aesRectRow (n:=4) i))
    (aesRectRow (n:=4) i) (aesRectBit (n:=4) i)

def aesRoundSubWires (i : Fin 256) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 0 ⟨i.val,hi⟩
  else aesRoundStateIndex 3 ⟨i.val-128,by have h := i.isLt; omega⟩

def aesRoundMixWires (i : Fin 256) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 3 (aesShiftRowsBitIndex ⟨i.val,hi⟩)
  else aesRoundStateIndex 4 ⟨i.val-128,by have h := i.isLt; omega⟩

def aesRoundAddWires (i : Fin 384) : Fin 640 :=
  if hi : i.val<128 then aesRoundStateIndex 4 ⟨i.val,hi⟩
  else if hk : i.val<256 then aesRoundStateIndex 1 ⟨i.val-128,by omega⟩
  else aesRoundStateIndex 2 ⟨i.val-256,by have h := i.isLt; omega⟩

theorem aes_round_sub_wires_slice (states : Assignment 640) :
    (fun i => states (aesRoundSubWires i))=
      joinAssignment (aesRoundStateSlice states 0) (aesRoundStateSlice states 3) := by
  funext i
  by_cases hi : i.val<128
  · simp only [aesRoundSubWires,joinAssignment,dite_eq_left hi,
      aesRoundStateSlice]
  · simp only [aesRoundSubWires,joinAssignment,dite_eq_right hi,
      aesRoundStateSlice]

theorem aes_round_mix_wires_slice (states : Assignment 640) :
    (fun i => states (aesRoundMixWires i))=
      joinAssignment (aesShiftRowsLsb (aesRoundStateSlice states 3))
        (aesRoundStateSlice states 4) := by
  funext i
  by_cases hi : i.val<128
  · simp only [aesRoundMixWires,joinAssignment,dite_eq_left hi,
      aesRoundStateSlice,aesShiftRowsLsb]
  · simp only [aesRoundMixWires,joinAssignment,dite_eq_right hi,
      aesRoundStateSlice]

theorem aes_round_add_wires_slice (states : Assignment 640) :
    (fun i => states (aesRoundAddWires i))=
      joinAssignment (joinAssignment (aesRoundStateSlice states 4)
        (aesRoundStateSlice states 1)) (aesRoundStateSlice states 2) := by
  funext i
  by_cases hi : i.val<128
  · have hk : i.val<256 := by omega
    simp only [aesRoundAddWires,joinAssignment,dite_eq_left hk,
      dite_eq_left hi,aesRoundStateSlice]
  · by_cases hk : i.val<256
    · simp only [aesRoundAddWires,dite_eq_right hi,joinAssignment,
        dite_eq_left hk,aesRoundStateSlice]
    · simp only [aesRoundAddWires,dite_eq_right hi,joinAssignment,
        dite_eq_right hk,aesRoundStateSlice]

end CryptoQUBO
