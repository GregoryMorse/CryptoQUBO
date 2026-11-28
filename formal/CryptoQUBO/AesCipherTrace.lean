module
public import CryptoQUBO.AesKeyExpansionReference
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_encrypt_normal_rounds_append (a b : List AesState) (state : AesState) :
    aesEncryptNormalRounds (a++b) state =
      aesEncryptNormalRounds b (aesEncryptNormalRounds a state) := by
  induction a generalizing state with
  | nil => rfl
  | cons key keys ih =>
    simp only [List.cons_append,aesEncryptNormalRounds,ih]

theorem aes_normal_rounds_trace (keys trace : Nat → AesState) (n : Nat)
    (h : ∀ i, i<n → aesNormalRoundReference (trace i) (keys (i+1))=trace (i+1)) :
    aesEncryptNormalRounds ((List.range n).map (fun i => keys (i+1))) (trace 0)=trace n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.range_succ,List.map_append,aes_encrypt_normal_rounds_append]
    have hn := ih (fun i hi => h i (by omega))
    simpa only [hn,List.map_cons,List.map_nil,aesEncryptNormalRounds] using h n (by omega)

theorem aes_cipher_reference_trace (keys trace : Nat → AesState) (n : Nat)
    (input output : AesState)
    (hinit : aesAddRoundKeyReference input (keys 0)=trace 0)
    (hstep : ∀ i, i<n → aesNormalRoundReference (trace i) (keys (i+1))=trace (i+1))
    (hlast : aesLastRoundReference (trace n) (keys (n+1))=output) :
    aesCipherReference (keys 0) ((List.range n).map (fun i => keys (i+1)))
      (keys (n+1)) input=output := by
  rw [aesCipherReference,hinit,aes_normal_rounds_trace keys trace n hstep,hlast]

theorem aes_key_expansion_schedule_of_fin (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord)
    (h : ∀ i : Fin (aesExpandedWordCount size),
      words i.val=aesKeyExpansionStep size key words i.val) :
    AesKeyExpansionSchedule size key words :=
  fun i hi => h ⟨i,hi⟩

def aesScheduleRoundKey (words : Nat → AesWord) (round : Nat) : AesState :=
  fun c => words (4*round+c.val)

theorem aes_schedule_round_key_reference (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (h : AesKeyExpansionSchedule size key words)
    (round : Nat) (hr : round≤aesRoundCount size) :
    aesScheduleRoundKey words round=aesRoundKeyReference size key round := by
  exact aes_key_expansion_schedule_round_key size key words h ⟨round,by omega⟩

theorem aes_encrypt_reference_schedule (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (h : AesKeyExpansionSchedule size key words)
    (input : AesState) :
    aesEncryptReference size key input =
      aesCipherReference (aesScheduleRoundKey words 0)
        ((List.range (aesRoundCount size-1)).map (fun i => aesScheduleRoundKey words (i+1)))
        (aesScheduleRoundKey words (aesRoundCount size)) input := by
  have h0 := aes_schedule_round_key_reference size key words h 0 (by omega)
  have hl := aes_schedule_round_key_reference size key words h (aesRoundCount size) (by omega)
  have hm : ((List.range (aesRoundCount size-1)).map (fun i => aesRoundKeyReference size key (i+1))) =
      ((List.range (aesRoundCount size-1)).map (fun i => aesScheduleRoundKey words (i+1))) := by
    apply List.map_congr_left
    intro i hi
    have hib : i<aesRoundCount size-1 := by simpa only [List.mem_range] using hi
    exact (aes_schedule_round_key_reference size key words h (i+1) (by omega)).symm
  unfold aesEncryptReference aesMiddleRoundKeys
  rw [←h0,←hl,hm]

theorem aes_encrypt_reference_trace (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (trace : Nat → AesState)
    (input output : AesState)
    (hs : AesKeyExpansionSchedule size key words)
    (hinit : aesAddRoundKeyReference input (aesScheduleRoundKey words 0)=trace 0)
    (hstep : ∀ i, i<aesRoundCount size-1 →
      aesNormalRoundReference (trace i) (aesScheduleRoundKey words (i+1))=trace (i+1))
    (hlast : aesLastRoundReference (trace (aesRoundCount size-1))
      (aesScheduleRoundKey words (aesRoundCount size))=output) :
    aesEncryptReference size key input=output := by
  rw [aes_encrypt_reference_schedule size key words hs input]
  have hn : aesRoundCount size-1+1=aesRoundCount size := by
    have := aes_round_count_pos size
    omega
  simpa only [hn] using aes_cipher_reference_trace (aesScheduleRoundKey words) trace _ input output
    hinit hstep (by simpa only [hn] using hlast)

end CryptoQUBO
