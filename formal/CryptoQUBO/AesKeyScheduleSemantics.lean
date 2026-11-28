module
public import CryptoQUBO.AesKeyScheduleQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesKeyTraceOriginalKey (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) : AesOriginalKey size :=
  fun i => aesSourceWordDecode (aesKeyTraceWord size v i.val)

def AesKeyTraceExpanded (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) : Prop :=
  ∃ key : AesOriginalKey size, ∀ i, i<aesExpandedWordCount size →
    aesKeyTraceWord size v i=aesSourceWordAssignment (aesExpandedWord size key i)

theorem aes_key_trace_recurrence_decode_schedule (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (hr : AesKeyTraceRecurrence size v) :
    AesKeyExpansionSchedule size (aesKeyTraceOriginalKey size v)
      (fun i => aesSourceWordDecode (aesKeyTraceWord size v i)) := by
  intro i hi
  by_cases hn : i<aesKeyWords size
  · simp only [aesKeyExpansionStep,dite_eq_left hn,aesKeyTraceOriginalKey]
  · have hs := aes_source_key_expansion_step size (aesKeyTraceOriginalKey size v)
      (fun j => aesSourceWordDecode (aesKeyTraceWord size v j)) i hi
    simp only [aesSourceKeyExpansionStep,dite_eq_right hn,
      aes_source_word_assignment_decode] at hs
    rw [←hr i (by omega) hi] at hs
    have hd := congrArg aesSourceWordDecode hs
    simpa only [aes_source_word_decode_assignment] using hd

theorem aes_key_trace_recurrence_expanded_words (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (hr : AesKeyTraceRecurrence size v)
    (i : Nat) (hi : i<aesExpandedWordCount size) :
    aesKeyTraceWord size v i=
      aesSourceWordAssignment (aesExpandedWord size (aesKeyTraceOriginalKey size v) i) := by
  have hd := aes_key_expansion_schedule_unique size (aesKeyTraceOriginalKey size v)
    (fun j => aesSourceWordDecode (aesKeyTraceWord size v j))
    (aes_key_trace_recurrence_decode_schedule size v hr) i hi
  have hb := congrArg aesSourceWordAssignment hd
  simpa only [aes_source_word_assignment_decode] using hb

theorem aes_key_trace_recurrence_iff_expanded (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) :
    AesKeyTraceRecurrence size v ↔ AesKeyTraceExpanded size v := by
  constructor
  · intro hr
    exact ⟨aesKeyTraceOriginalKey size v,aes_key_trace_recurrence_expanded_words size v hr⟩
  · rintro ⟨key,hk⟩ i hn hi
    have hpos := aes_key_words_pos size
    rw [hk i hi,hk (i-aesKeyWords size) (by omega),hk (i-1) (by omega)]
    rw [aes_source_key_expansion_temp size i _ hn hi,aes_source_word_xor_assignment,
      ←aes_expanded_word_noninitial size key i hn]

theorem aes_key_trace_expanded_key_unique (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (key : AesOriginalKey size)
    (hk : ∀ i, i<aesExpandedWordCount size →
      aesKeyTraceWord size v i=aesSourceWordAssignment (aesExpandedWord size key i)) :
    key=aesKeyTraceOriginalKey size v := by
  funext i
  have hb := hk i.val (by have h := aes_key_words_lt_expanded size; have hi := i.isLt; omega)
  rw [aes_expanded_word_initial size key i] at hb
  have hd := congrArg aesSourceWordDecode hb
  simpa only [aesKeyTraceOriginalKey,aes_source_word_decode_assignment] using hd.symm

theorem aes_key_trace_recurrence_round_key (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (hr : AesKeyTraceRecurrence size v)
    (round : Fin (aesRoundCount size+1)) :
    (fun c : Fin 4 => aesSourceWordDecode (aesKeyTraceWord size v (4*round.val+c.val))) =
      aesRoundKeyReference size (aesKeyTraceOriginalKey size v) round.val := by
  exact aes_key_expansion_schedule_round_key size (aesKeyTraceOriginalKey size v)
    (fun i => aesSourceWordDecode (aesKeyTraceWord size v i))
    (aes_key_trace_recurrence_decode_schedule size v hr) round

theorem aes_key_schedule_qubo_encodes_expanded {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesExpandedWordCount size*32))
        (s : Assignment (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size))) =>
        (aesKeyScheduleQubo q he size).eval (joinAssignment v s))
      (AesKeyTraceExpanded size) := by
  have hr := aes_key_schedule_qubo_encodes_recurrence q he size
  exact ⟨hr.nonnegative,fun v => (hr.zero_iff v).trans
    (aes_key_trace_recurrence_iff_expanded size v)⟩

theorem aes_key_schedule_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize)
    (z : Assignment (aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size))) :
    0≤(aesKeyScheduleQubo q he size).eval z := by
  let n := aesExpandedWordCount size*32
  let a := constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size)
  let x : Assignment n := fun i => z (inputIndex n a i)
  let s : Assignment a := fun i => z (auxIndex n a i)
  have hz : joinAssignment x s=z := join_assignment_split n a z
  rw [←hz]
  exact (aes_key_schedule_qubo_encodes_recurrence q he size).nonnegative x s

end CryptoQUBO
