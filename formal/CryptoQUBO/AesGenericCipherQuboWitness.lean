module
public import CryptoQUBO.AesCipherQuboPacking
public import CryptoQUBO.AesGenericCipherQuboSemantics
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherKeyTraceOfWords (size : AesKeySize) (words : Nat → AesWord) :
    Assignment (aesExpandedWordCount size*32) :=
  aesKeyTracePack size (fun word => aesSourceWordAssignment (words word.val))

theorem aes_cipher_key_trace_of_words_at (size : AesKeySize)
    (words : Nat → AesWord) (i : Nat) (hi : i<aesExpandedWordCount size) :
    aesKeyTraceWord size (aesCipherKeyTraceOfWords size words) i=
      aesSourceWordAssignment (words i) :=
  aes_key_trace_word_pack size _ ⟨i,hi⟩

theorem aes_cipher_key_trace_of_schedule_recurrence (size : AesKeySize)
    (key : AesOriginalKey size) (words : Nat → AesWord) (hs : AesKeyExpansionSchedule size key words) :
    AesKeyTraceRecurrence size (aesCipherKeyTraceOfWords size words) := by
  intro i hn hi
  have hp := aes_key_words_pos size
  rw [aes_cipher_key_trace_of_words_at size words i hi,
    aes_cipher_key_trace_of_words_at size words (i-aesKeyWords size) (by omega),
    aes_cipher_key_trace_of_words_at size words (i-1) (by omega),
    aes_source_key_expansion_temp size i _ hn hi,aes_source_word_xor_assignment]
  apply congrArg aesSourceWordAssignment
  rw [hs i hi]
  simp only [aesKeyExpansionStep,dite_eq_right (by omega : ¬i<aesKeyWords size)]

theorem aes_cipher_key_trace_of_words_round (size : AesKeySize) (words : Nat → AesWord)
    (round : Fin (aesRoundCount size+1)) :
    aesKeyScheduleRoundBits size (aesCipherKeyTraceOfWords size words) round=
      aesRectLsbAssignment (aesScheduleRoundKey words round.val) := by
  rw [aes_key_schedule_round_bits_decode]
  congr 1
  funext c
  rw [aes_cipher_key_trace_of_words_at size words _ (aes_round_key_index_bound size round c),
    aes_source_word_decode_assignment]
  rfl

def aesCipherStatesOfTrace (size : AesKeySize) (input output : AesState) (trace : Nat → AesState) :
    Fin (aesCipherStateCount size) → Assignment 128 :=
  fun slot => aesRectLsbAssignment
    (if slot.val=0 then input
     else if slot.val=aesRoundCount size+1 then output
     else trace (slot.val-1))

def aesCipherLogicalOfTrace (size : AesKeySize) (words : Nat → AesWord)
    (input output : AesState) (trace : Nat → AesState) :
    Assignment (aesCipherLogicalCount size) :=
  aesCipherLogicalPack size (aesCipherKeyTraceOfWords size words)
    (aesCipherStatesOfTrace size input output trace)

theorem aes_cipher_logical_of_trace_round_input (size : AesKeySize) (words : Nat → AesWord)
    (input output : AesState) (trace : Nat → AesState) (round : Fin (aesRoundCount size+1)) :
    aesCipherStateSlice size (aesCipherLogicalOfTrace size words input output trace)
      (aesCipherRoundInputSlot size round)=
      aesRectLsbAssignment (if round.val=0 then input else trace (round.val-1)) := by
  have hl : round.val≠aesRoundCount size+1 := by have hr := round.isLt; omega
  simp only [aesCipherLogicalOfTrace,aes_cipher_state_slice_logical_pack,
    aesCipherStatesOfTrace,aesCipherRoundInputSlot,ite_eq_right hl]

theorem aes_cipher_logical_of_trace_round_output (size : AesKeySize) (words : Nat → AesWord)
    (input output : AesState) (trace : Nat → AesState) (round : Fin (aesRoundCount size+1)) :
    aesCipherStateSlice size (aesCipherLogicalOfTrace size words input output trace)
      (aesCipherRoundOutputSlot size round)=
      aesRectLsbAssignment (if round.val=aesRoundCount size then output else trace round.val) := by
  have h0 : round.val+1≠0 := by omega
  simp only [aesCipherLogicalOfTrace,aes_cipher_state_slice_logical_pack,
    aesCipherStatesOfTrace,aesCipherRoundOutputSlot,ite_eq_right h0,
    Nat.add_right_cancel_iff,Nat.add_sub_cancel]

theorem aes_cipher_logical_of_constraints_graph (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (input output : AesState) (trace : Nat → AesState)
    (hc : AesEncryptionConstraints size key input output words trace) :
    AesCipherTraceGraph size (aesCipherLogicalOfTrace size words input output trace) := by
  have hpos := aes_round_count_pos size
  constructor
  · rw [aesCipherLogicalOfTrace,aes_cipher_key_bits_logical_pack]
    exact aes_cipher_key_trace_of_schedule_recurrence size key words hc.schedule
  · intro round
    change AesCipherRoundBitRelation size round _ _ _
    rw [aes_cipher_logical_of_trace_round_input,aes_cipher_logical_of_trace_round_output]
    have hk : aesCipherKeyBits size (aesCipherLogicalOfTrace size words input output trace)=
        aesCipherKeyTraceOfWords size words := aes_cipher_key_bits_logical_pack size _ _
    rw [hk,aes_cipher_key_trace_of_words_round]
    by_cases h0 : round.val=0
    · have hn : 0≠aesRoundCount size := by omega
      simp [AesCipherRoundBitRelation,h0,hn]
      rw [←hc.initial,aes_rect_lsb_add_round_key]
    · by_cases hl : round.val=aesRoundCount size
      · have hn : aesRoundCount size≠0 := by omega
        simp [AesCipherRoundBitRelation,hl,hn,
          aesLastRoundLsbReference,aes_rect_decode_assignment]
        exact (congrArg (@aesRectLsbAssignment 4) hc.last).symm
      · have hr := round.isLt
        have hi : round.val-1<aesRoundCount size-1 := by omega
        have hs : round.val-1+1=round.val := by omega
        have hcstep := hc.rounds (round.val-1) hi
        rw [hs] at hcstep
        simp only [AesCipherRoundBitRelation,ite_eq_right h0,ite_eq_right hl,
          aesNormalRoundLsbReference,aes_rect_decode_assignment]
        exact (congrArg (@aesRectLsbAssignment 4) hcstep).symm

def aesForward32CipherCanonicalLogical (size : AesKeySize) (key : AesOriginalKey size)
    (input : AesState) : Assignment (aesCipherLogicalCount size) :=
  aesCipherLogicalOfTrace size (aesExpandedWord size key) input
    (aesEncryptReference size key input) (aesNormalReferenceTrace (aesExpandedWord size key) input)

theorem aes_forward32_cipher_canonical_graph (size : AesKeySize) (key : AesOriginalKey size)
    (input : AesState) :
    AesCipherTraceGraph size (aesForward32CipherCanonicalLogical size key input) :=
  aes_cipher_logical_of_constraints_graph size key _ input _ _
    (aes_encryption_constraints_canonical size key input)

end CryptoQUBO
