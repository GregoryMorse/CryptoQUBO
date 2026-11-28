module
public import CryptoQUBO.AesCipherTrace
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesNormalReferenceTrace (words : Nat → AesWord) (input : AesState) : Nat → AesState
  | 0 => aesAddRoundKeyReference input (aesScheduleRoundKey words 0)
  | n+1 => aesNormalRoundReference (aesNormalReferenceTrace words input n)
      (aesScheduleRoundKey words (n+1))

theorem aes_normal_reference_trace_initial (words : Nat → AesWord) (input : AesState) :
    aesNormalReferenceTrace words input 0 =
      aesAddRoundKeyReference input (aesScheduleRoundKey words 0) := by
  rfl

theorem aes_normal_reference_trace_step (words : Nat → AesWord) (input : AesState)
    (n : Nat) :
    aesNormalRoundReference (aesNormalReferenceTrace words input n)
      (aesScheduleRoundKey words (n+1))=aesNormalReferenceTrace words input (n+1) := by
  rfl

structure AesEncryptionConstraints (size : AesKeySize) (key : AesOriginalKey size)
    (input output : AesState) (words : Nat → AesWord) (trace : Nat → AesState) : Prop where
  schedule : AesKeyExpansionSchedule size key words
  initial : aesAddRoundKeyReference input (aesScheduleRoundKey words 0)=trace 0
  rounds : ∀ i, i<aesRoundCount size-1 →
    aesNormalRoundReference (trace i) (aesScheduleRoundKey words (i+1))=trace (i+1)
  last : aesLastRoundReference (trace (aesRoundCount size-1))
    (aesScheduleRoundKey words (aesRoundCount size))=output

theorem aes_encryption_constraints_sound (size : AesKeySize) (key : AesOriginalKey size)
    (input output : AesState) (words : Nat → AesWord) (trace : Nat → AesState)
    (h : AesEncryptionConstraints size key input output words trace) :
    output=aesEncryptReference size key input :=
  (aes_encrypt_reference_trace size key words trace input output
    h.schedule h.initial h.rounds h.last).symm

theorem aes_encryption_constraints_trace_unique (size : AesKeySize) (key : AesOriginalKey size)
    (input output : AesState) (words : Nat → AesWord) (trace : Nat → AesState)
    (h : AesEncryptionConstraints size key input output words trace) :
    ∀ i, i≤aesRoundCount size-1 → trace i=aesNormalReferenceTrace words input i := by
  intro i
  induction i with
  | zero =>
    intro _
    exact h.initial.symm
  | succ i ih =>
    intro hib
    rw [←h.rounds i (by omega),aesNormalReferenceTrace,ih (by omega)]

theorem aes_encryption_constraints_canonical (size : AesKeySize) (key : AesOriginalKey size)
    (input : AesState) :
    AesEncryptionConstraints size key input (aesEncryptReference size key input)
      (aesExpandedWord size key)
      (aesNormalReferenceTrace (aesExpandedWord size key) input) := by
  let words := aesExpandedWord size key
  let trace := aesNormalReferenceTrace words input
  have hs := aes_expanded_word_is_schedule size key
  have hstep : ∀ i, i<aesRoundCount size-1 →
      aesNormalRoundReference (trace i) (aesScheduleRoundKey words (i+1))=trace (i+1) :=
    fun i _ => aes_normal_reference_trace_step words input i
  have ht := aes_normal_rounds_trace (aesScheduleRoundKey words) trace
    (aesRoundCount size-1) hstep
  refine ⟨hs,rfl,hstep,?_⟩
  rw [aes_encrypt_reference_schedule size key words hs input,aesCipherReference]
  change aesLastRoundReference (trace (aesRoundCount size-1))
      (aesScheduleRoundKey words (aesRoundCount size)) =
    aesLastRoundReference
      (aesEncryptNormalRounds
        ((List.range (aesRoundCount size-1)).map (fun i => aesScheduleRoundKey words (i+1)))
        (trace 0))
      (aesScheduleRoundKey words (aesRoundCount size))
  rw [ht]

theorem aes_encryption_constraints_unique_output (size : AesKeySize)
    (key : AesOriginalKey size) (input a b : AesState)
    (wordsA wordsB : Nat → AesWord) (traceA traceB : Nat → AesState)
    (ha : AesEncryptionConstraints size key input a wordsA traceA)
    (hb : AesEncryptionConstraints size key input b wordsB traceB) :
    a=b := by
  rw [aes_encryption_constraints_sound size key input a wordsA traceA ha,
    aes_encryption_constraints_sound size key input b wordsB traceB hb]

theorem aes_encryption_constraints_iff_reference (size : AesKeySize)
    (key : AesOriginalKey size) (input output : AesState) :
    (∃ words trace, AesEncryptionConstraints size key input output words trace) ↔
      output=aesEncryptReference size key input := by
  constructor
  · intro ⟨words,trace,h⟩
    exact aes_encryption_constraints_sound size key input output words trace h
  · intro h
    subst output
    exact ⟨aesExpandedWord size key,aesNormalReferenceTrace (aesExpandedWord size key) input,
      aes_encryption_constraints_canonical size key input⟩

theorem aes_encryption_constraints_iff_decrypt (size : AesKeySize)
    (key : AesOriginalKey size) (input output : AesState) :
    (∃ words trace, AesEncryptionConstraints size key input output words trace) ↔
      aesDecryptReference size key output=input := by
  rw [aes_encryption_constraints_iff_reference]
  constructor
  · intro h
    rw [h,aes_decrypt_encrypt_reference]
  · intro h
    have he := congrArg (aesEncryptReference size key) h
    simpa only [aes_encrypt_decrypt_reference] using he

end CryptoQUBO
