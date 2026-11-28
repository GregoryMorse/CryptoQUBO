module
public import CryptoQUBO.AesGenericNormalRoundQuboSemantics
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesLastRoundSubWires (i : Fin 256) : Fin 512 :=
  if hi : i.val<128 then ⟨i.val,by omega⟩
  else ⟨384+(i.val-128),by have h := i.isLt; omega⟩

def aesLastRoundAddWires (i : Fin 384) : Fin 512 :=
  if hi : i.val<128 then
    ⟨384+(aesShiftRowsBitIndex ⟨i.val,hi⟩).val,
      by have h := (aesShiftRowsBitIndex ⟨i.val,hi⟩).isLt; omega⟩
  else ⟨i.val,by have h := i.isLt; omega⟩

theorem aes_last_round_sub_wires (input key output sub : Assignment 128) :
    (fun i => joinAssignment (aesRoundExternalBits input key output) sub
      (aesLastRoundSubWires i))=joinAssignment input sub := by
  funext i
  by_cases hi : i.val<128
  · have h256 : i.val<256 := by omega
    have h384 : i.val<384 := by omega
    simp only [aesLastRoundSubWires,aesRoundExternalBits,
      joinAssignment,Fin.val_mk,dite_eq_left h384,dite_eq_left h256,dite_eq_left hi]
  · have h384 : ¬384+(i.val-128)<384 := by omega
    simp only [aesLastRoundSubWires,aesRoundExternalBits,
      joinAssignment,Fin.val_mk,dite_eq_right h384,dite_eq_right hi,
      Nat.add_sub_cancel_left]

theorem aes_last_round_add_wires (input key output sub : Assignment 128) :
    (fun i => joinAssignment (aesRoundExternalBits input key output) sub
      (aesLastRoundAddWires i))=
        joinAssignment (joinAssignment (aesShiftRowsLsb sub) key) output := by
  funext i
  by_cases hi : i.val<128
  · have h256 : i.val<256 := by omega
    have h384 : ¬384+(aesShiftRowsBitIndex ⟨i.val,hi⟩).val<384 := by omega
    simp only [aesLastRoundAddWires,aesRoundExternalBits,
      joinAssignment,Fin.val_mk,dite_eq_right h384,dite_eq_left h256,dite_eq_left hi,
      Nat.add_sub_cancel_left,aesShiftRowsLsb]
  · have h384 : i.val<384 := i.isLt
    by_cases hk : i.val<256
    · simp only [aesLastRoundAddWires,aesRoundExternalBits,
        joinAssignment,Fin.val_mk,dite_eq_left h384,dite_eq_left hk,dite_eq_right hi]
    · simp only [aesLastRoundAddWires,dite_eq_right hi,aesRoundExternalBits,
        joinAssignment,Fin.val_mk,dite_eq_left h384,dite_eq_right hk]

def aesLastRoundAddLift : Quadratic 640 :=
  quboLiftQubo (a:=128) aesLastRoundAddWires aesAddRoundKeyQubo

def aesLastRoundLogicalAssignment (states : (AesState × AesState × AesState) × AesState) :
    Assignment 512 :=
  joinAssignment (aesRoundExternalAssignment states.1.1 states.1.2.1 states.1.2.2)
    (aesRectLsbAssignment states.2)

theorem aes_last_round_flat_assignment_assoc (external : Assignment 384)
    (sub : Assignment 128) (aux : Assignment 2128) :
    joinAssignment (joinAssignment external sub) aux =
      joinAssignment external (joinAssignment sub aux) := by
  funext i
  exact join_assignment_assoc_at external sub aux i

def aesLastRoundLsbReference (input key : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesLastRoundReference
    (aesRectLsbDecode (n:=4) input) (aesRectLsbDecode (n:=4) key))

def aesInverseLastRoundLsbReference (input key : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesInverseLastRoundReference
    (aesRectLsbDecode (n:=4) input) (aesRectLsbDecode (n:=4) key))

theorem aes_last_round_lsb_graph (input key output : Assignment 128) :
    aesRectLsbDecode (n:=4) output =
      aesLastRoundReference (aesRectLsbDecode (n:=4) input)
        (aesRectLsbDecode (n:=4) key) ↔ output=aesLastRoundLsbReference input key := by
  constructor
  · intro h
    have he := congrArg (@aesRectLsbAssignment 4) h
    simpa only [aes_rect_assignment_decode,aesLastRoundLsbReference] using he
  · intro h
    have hd := congrArg (@aesRectLsbDecode 4) h
    simpa only [aesLastRoundLsbReference,aes_rect_decode_assignment] using hd

theorem aes_inverse_last_round_lsb_reference (input key : Assignment 128) :
    aesInverseLastRoundLsbReference (aesLastRoundLsbReference input key) key=input := by
  rw [aesInverseLastRoundLsbReference,aesLastRoundLsbReference,
    aes_rect_decode_assignment,aes_inverse_last_round_reference,aes_rect_assignment_decode]

theorem aes_last_round_inverse_lsb_reference (input key : Assignment 128) :
    aesLastRoundLsbReference (aesInverseLastRoundLsbReference input key) key=input := by
  rw [aesLastRoundLsbReference,aesInverseLastRoundLsbReference,
    aes_rect_decode_assignment,aes_last_round_inverse_reference,aes_rect_assignment_decode]

end CryptoQUBO
