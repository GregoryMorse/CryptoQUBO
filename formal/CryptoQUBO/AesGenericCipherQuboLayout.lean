module
public import CryptoQUBO.AesKeyScheduleRoundWires
public import CryptoQUBO.AesGenericRoundCompiledConstraints
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherStateCount (size : AesKeySize) : Nat := aesRoundCount size+2

def aesCipherLogicalCount (size : AesKeySize) : Nat :=
  aesExpandedWordCount size*32+aesCipherStateCount size*128

def aesCipherStateIndex (size : AesKeySize) (slot : Fin (aesCipherStateCount size))
    (bit : Fin 128) : Fin (aesCipherStateCount size*128) :=
  ⟨slot.val*128+bit.val,by have hs := slot.isLt; have hb := bit.isLt; omega⟩

def aesCipherKeyBits (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    Assignment (aesExpandedWordCount size*32) :=
  fun i => v (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128) i)

def aesCipherStateSlice (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size))
    (slot : Fin (aesCipherStateCount size)) : Assignment 128 :=
  fun bit => v (auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
    (aesCipherStateIndex size slot bit))

def aesCipherRoundInputSlot (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    Fin (aesCipherStateCount size) :=
  ⟨round.val,by have h := round.isLt; unfold aesCipherStateCount; omega⟩

def aesCipherRoundOutputSlot (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    Fin (aesCipherStateCount size) :=
  ⟨round.val+1,by have h := round.isLt; unfold aesCipherStateCount; omega⟩

def aesCipherRoundWires (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    Fin 384 → Fin (aesCipherLogicalCount size) :=
  fun bit =>
    if hi : bit.val<128 then
      auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
        (aesCipherStateIndex size (aesCipherRoundInputSlot size round) ⟨bit.val,hi⟩)
    else if hk : bit.val<256 then
      inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
        (aesKeyScheduleRoundWires size round ⟨bit.val-128,by omega⟩)
    else auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesCipherStateIndex size (aesCipherRoundOutputSlot size round)
        ⟨bit.val-256,by have h := bit.isLt; omega⟩)

theorem aes_cipher_round_wires_assignment (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    (fun bit => v (aesCipherRoundWires size round bit)) =
      aesRoundExternalBits
        (aesCipherStateSlice size v (aesCipherRoundInputSlot size round))
        (aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round)
        (aesCipherStateSlice size v (aesCipherRoundOutputSlot size round)) := by
  funext bit
  by_cases h128 : bit.val<128
  · have h256 : bit.val<256 := by omega
    simp [aesCipherRoundWires,aesRoundExternalBits,joinAssignment,h128,h256,
      aesCipherStateSlice]
  · by_cases h256 : bit.val<256
    · simp [aesCipherRoundWires,aesRoundExternalBits,joinAssignment,h128,h256,
        aesKeyScheduleRoundBits,aesCipherKeyBits]
    · simp [aesCipherRoundWires,aesRoundExternalBits,joinAssignment,h128,h256,
        aesCipherStateSlice]

def AesCipherRoundBitRelation (size : AesKeySize)
    (round : Fin (aesRoundCount size+1)) (input key output : Assignment 128) : Prop :=
  if round.val=0 then output=(fun i => Bool.xor (input i) (key i))
  else if round.val=aesRoundCount size then output=aesLastRoundLsbReference input key
  else output=aesNormalRoundLsbReference input key

end CryptoQUBO
