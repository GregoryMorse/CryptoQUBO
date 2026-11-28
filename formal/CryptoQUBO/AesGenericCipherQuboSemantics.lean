module
public import CryptoQUBO.AesGenericCipherQuboFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherStateAt (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size))
    (slot : Nat) : Assignment 128 :=
  if hs : slot<aesCipherStateCount size then aesCipherStateSlice size v ⟨slot,hs⟩
  else fun _ => false

theorem aes_cipher_round_input_slice_at (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    aesCipherStateSlice size v (aesCipherRoundInputSlot size round)=
      aesCipherStateAt size v round.val := by
  have h : round.val<aesCipherStateCount size := by
    have hr := round.isLt
    unfold aesCipherStateCount
    omega
  simp only [aesCipherStateAt,dite_eq_left h,aesCipherRoundInputSlot]

theorem aes_cipher_round_output_slice_at (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    aesCipherStateSlice size v (aesCipherRoundOutputSlot size round)=
      aesCipherStateAt size v (round.val+1) := by
  have h : round.val+1<aesCipherStateCount size := by
    have hr := round.isLt
    unfold aesCipherStateCount
    omega
  simp only [aesCipherStateAt,dite_eq_left h,aesCipherRoundOutputSlot]

def aesCipherTraceWords (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    Nat → AesWord :=
  fun i => aesSourceWordDecode (aesKeyTraceWord size (aesCipherKeyBits size v) i)

def aesCipherDecodedTrace (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    Nat → AesState :=
  fun i => aesRectLsbDecode (n:=4) (aesCipherStateAt size v (i+1))

theorem aes_cipher_round_key_bits_decode (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round =
      aesRectLsbAssignment (aesScheduleRoundKey (aesCipherTraceWords size v) round.val) := by
  exact aes_key_schedule_round_bits_decode size (aesCipherKeyBits size v) round

theorem aes_cipher_trace_graph_encryption_constraints (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (hg : AesCipherTraceGraph size v) :
    AesEncryptionConstraints size (aesKeyTraceOriginalKey size (aesCipherKeyBits size v))
      (aesRectLsbDecode (n:=4) (aesCipherStateAt size v 0))
      (aesRectLsbDecode (n:=4) (aesCipherStateAt size v (aesRoundCount size+1)))
      (aesCipherTraceWords size v) (aesCipherDecodedTrace size v) := by
  have hp := aes_round_count_pos size
  refine ⟨aes_key_trace_recurrence_decode_schedule size (aesCipherKeyBits size v) hg.1,?_,?_,?_⟩
  · let round : Fin (aesRoundCount size+1) := ⟨0,by omega⟩
    have hi := hg.2 round
    rw [aes_cipher_round_input_slice_at,aes_cipher_round_output_slice_at,
      aes_cipher_round_key_bits_decode] at hi
    simp only [AesCipherRoundBitRelation,round,ite_true] at hi
    apply aes_rect_assignment_injective 4
    change aesRectLsbAssignment (aesAddRoundKeyReference _ _)=
      aesRectLsbAssignment (aesRectLsbDecode (n:=4) (aesCipherStateAt size v 1))
    rw [aes_rect_lsb_add_round_key,aes_rect_assignment_decode,aes_rect_assignment_decode]
    exact hi.symm
  · intro i hib
    let round : Fin (aesRoundCount size+1) := ⟨i+1,by omega⟩
    have hr0 : round.val≠0 := by change i+1≠0; omega
    have hrl : round.val≠aesRoundCount size := by change i+1≠aesRoundCount size; omega
    have hi := hg.2 round
    rw [aes_cipher_round_input_slice_at,aes_cipher_round_output_slice_at,
      aes_cipher_round_key_bits_decode] at hi
    simp only [AesCipherRoundBitRelation,ite_eq_right hr0,ite_eq_right hrl,round] at hi
    have hd := congrArg (@aesRectLsbDecode 4) hi
    simp only [aesNormalRoundLsbReference,aes_rect_decode_assignment,
      aes_rect_decode_assignment] at hd
    exact hd.symm
  · let round : Fin (aesRoundCount size+1) := ⟨aesRoundCount size,by omega⟩
    have hr0 : round.val≠0 := by change aesRoundCount size≠0; omega
    have hi := hg.2 round
    rw [aes_cipher_round_input_slice_at,aes_cipher_round_output_slice_at,
      aes_cipher_round_key_bits_decode] at hi
    simp only [AesCipherRoundBitRelation,ite_eq_right hr0,round,ite_true] at hi
    have hd := congrArg (@aesRectLsbDecode 4) hi
    simp only [aesLastRoundLsbReference,aes_rect_decode_assignment,
      aes_rect_decode_assignment] at hd
    have hn : aesRoundCount size-1+1=aesRoundCount size := by omega
    change aesLastRoundReference
      (aesRectLsbDecode (n:=4) (aesCipherStateAt size v (aesRoundCount size-1+1))) _=_
    rw [hn]
    exact hd.symm

theorem aes_cipher_trace_graph_output (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (hg : AesCipherTraceGraph size v) :
    aesCipherStateAt size v (aesRoundCount size+1)=
      aesRectLsbAssignment (aesEncryptReference size
        (aesKeyTraceOriginalKey size (aesCipherKeyBits size v))
        (aesRectLsbDecode (n:=4) (aesCipherStateAt size v 0))) := by
  have hs := aes_encryption_constraints_sound size
    (aesKeyTraceOriginalKey size (aesCipherKeyBits size v)) _ _
    (aesCipherTraceWords size v) (aesCipherDecodedTrace size v)
    (aes_cipher_trace_graph_encryption_constraints size v hg)
  have hb := congrArg (@aesRectLsbAssignment 4) hs
  simpa only [aes_rect_assignment_decode] using hb

end CryptoQUBO
