module
public import CryptoQUBO.AesKeyScheduleQubo
public import CryptoQUBO.AesWordXorCoefficientBounds
public import Mathlib.Data.List.Nodup
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

/-- The three source-word registers are distinct for every AES key size. -/
theorem aes_key_schedule_word_wires_injective (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) :
    Function.Injective (aesKeyScheduleWordWires size entry) := by
  intro a b h
  have hk : 2 ≤ aesKeyWords size := by cases size <;> decide
  have he := aes_source_key_group_index_bounds size entry
  have ha := a.isLt
  have hb := b.isLt
  have hv := congrArg Fin.val h
  simp only [aesKeyScheduleWordWires] at hv
  split_ifs at hv <;> simp only [aesKeyTraceIndex] at hv
  all_goals apply Fin.ext; omega

/-- A logical wire can occur only in its own output row or the two later input rows. -/
theorem aes_key_schedule_word_wire_incidence (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (wire : Fin 96)
    (v : Fin (aesExpandedWordCount size*32))
    (h : aesKeyScheduleWordWires size entry wire = v) :
    aesSourceKeyGroupIndex size entry = v.val/32 ∨
      aesSourceKeyGroupIndex size entry = v.val/32+1 ∨
      aesSourceKeyGroupIndex size entry = v.val/32+aesKeyWords size := by
  have hk : 2 ≤ aesKeyWords size := by cases size <;> decide
  have he := aes_source_key_group_index_bounds size entry
  have hl := wire.isLt
  have hv := congrArg Fin.val h
  simp only [aesKeyScheduleWordWires] at hv
  split_ifs at hv <;> simp only [aesKeyTraceIndex] at hv <;> omega

def aesKeyScheduleWireEntries (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) : List (AesSourceKeyGroupEntry size) :=
  (aesSourceKeyGroupedProgram size).filter
    (fun entry => decide (∃ wire : Fin 96, aesKeyScheduleWordWires size entry wire = v))

/-- Count the actual source-program occurrences, with no assumed degree cap. -/
theorem aes_key_schedule_wire_multiplicity_le_three (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    (aesKeyScheduleWireEntries size v).length ≤ 3 := by
  have hn : ((aesSourceKeyGroupedProgram size).map
      (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  have hs : List.Sublist ((aesKeyScheduleWireEntries size v).map
      (aesSourceKeyGroupIndex size))
      ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)) := by
    unfold aesKeyScheduleWireEntries
    exact List.Sublist.map _ List.filter_sublist
  have hh := List.Nodup.sublist hs hn
  have hc : ((aesKeyScheduleWireEntries size v).map
      (aesSourceKeyGroupIndex size)) ⊆ [v.val/32,v.val/32+1,v.val/32+aesKeyWords size] := by
    intro n hn
    obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hn
    have hm := (List.mem_filter.mp he).2
    obtain ⟨wire,hw⟩ := of_decide_eq_true hm
    have hi := aes_key_schedule_word_wire_incidence size entry wire v hw
    simpa only [List.mem_cons,List.not_mem_nil,or_false] using hi
  have h := hh.length_le_of_subset hc
  simpa only [List.length_map,List.length_cons,List.length_nil] using h

/-- A pair of distinct source-word registers is shared by at most one generated row.
The three possible word-distance classes are 1, Nk-1 and Nk, all different for AES. -/
theorem aes_key_schedule_distinct_word_pair_unique (size : AesKeySize)
    (e f : AesSourceKeyGroupEntry size) (p q : Nat) (hpq : p < q)
    (hep : p = aesSourceKeyGroupIndex size e-1 ∨
      p = aesSourceKeyGroupIndex size e-aesKeyWords size ∨ p = aesSourceKeyGroupIndex size e)
    (heq : q = aesSourceKeyGroupIndex size e-1 ∨
      q = aesSourceKeyGroupIndex size e-aesKeyWords size ∨ q = aesSourceKeyGroupIndex size e)
    (hfp : p = aesSourceKeyGroupIndex size f-1 ∨
      p = aesSourceKeyGroupIndex size f-aesKeyWords size ∨ p = aesSourceKeyGroupIndex size f)
    (hfq : q = aesSourceKeyGroupIndex size f-1 ∨
      q = aesSourceKeyGroupIndex size f-aesKeyWords size ∨ q = aesSourceKeyGroupIndex size f) :
    aesSourceKeyGroupIndex size e = aesSourceKeyGroupIndex size f := by
  have hk : 4 ≤ aesKeyWords size := by cases size <;> decide
  have he := aes_source_key_group_index_bounds size e
  have hf := aes_source_key_group_index_bounds size f
  rcases hep with hep | hep | hep <;> rcases heq with heq | heq | heq <;>
    rcases hfp with hfp | hfp | hfp <;> rcases hfq with hfq | hfq | hfq <;> omega

theorem coefficient_zero_join (n m : Nat) :
    joinAssignment (coefficientZeroAssignment n) (coefficientZeroAssignment m) =
      coefficientZeroAssignment (n+m) := by
  funext i
  simp [joinAssignment,coefficientZeroAssignment]

theorem coefficient_one_join_input {n m : Nat} (v : Fin n) :
    joinAssignment (coefficientOneAssignment v) (coefficientZeroAssignment m) =
      coefficientOneAssignment (inputIndex n m v) := by
  funext i
  have hv := v.isLt
  simp only [joinAssignment,coefficientOneAssignment,coefficientZeroAssignment,inputIndex]
  split
  · simp only [Fin.ext_iff]
  · next h =>
    have hi : i.val ≠ v.val := by omega
    simp [Fin.ext_iff,hi]

theorem pullback_primary_constant_coefficient (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) :
    (pullbackPrimaryQubo n k m w q).constant = q.constant := by
  have h := pullback_primary_qubo_eval n k m w q
    (coefficientZeroAssignment n) (coefficientZeroAssignment m)
  change (pullbackPrimaryQubo n k m w q).eval
      (joinAssignment (coefficientZeroAssignment n) (coefficientZeroAssignment m)) =
    q.eval (joinAssignment (coefficientZeroAssignment k) (coefficientZeroAssignment m)) at h
  rw [coefficient_zero_join,coefficient_zero_join,
    quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval] at h
  exact h

/-- Injective primary wiring transports an actual diagonal without any alias folding. -/
theorem pullback_primary_linear_at_injective (n k m : Nat) (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+m)) (v : Fin k) :
    (pullbackPrimaryQubo n k m w q).linear (inputIndex n m (w v)) =
      q.linear (inputIndex k m v) := by
  have ha : (fun i => coefficientOneAssignment (w v) (w i)) =
      coefficientOneAssignment v := by
    funext i
    simp only [coefficientOneAssignment,hw.eq_iff]
  have h := pullback_primary_qubo_eval n k m w q
    (coefficientOneAssignment (w v)) (coefficientZeroAssignment m)
  rw [ha,coefficient_one_join_input,coefficient_one_join_input,
    quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    pullback_primary_constant_coefficient] at h
  omega

theorem pullback_primary_linear_outside_image (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (v : Fin n) (hv : ¬∃ i, w i=v) :
    (pullbackPrimaryQubo n k m w q).linear (inputIndex n m v) = 0 := by
  have ha : (fun i => coefficientOneAssignment v (w i)) = coefficientZeroAssignment k := by
    funext i
    have hn : w i ≠ v := fun h => hv ⟨i,h⟩
    simp [coefficientOneAssignment,coefficientZeroAssignment,hn]
  have h := pullback_primary_qubo_eval n k m w q
    (coefficientOneAssignment v) (coefficientZeroAssignment m)
  rw [ha,coefficient_one_join_input,coefficient_zero_join,
    quadratic_coefficient_one_eval,quadratic_coefficient_zero_eval,
    pullback_primary_constant_coefficient] at h
  omega

def aesKeySchedulePlainWordQubo (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    Quadratic (aesExpandedWordCount size*32+32) :=
  pullbackPrimaryQubo (aesExpandedWordCount size*32) 96 32
    (aesKeyScheduleWordWires size entry) aesWordXorQubo

theorem aes_key_schedule_plain_word_logical_diagonal (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    (aesKeySchedulePlainWordQubo size entry).linear (inputIndex _ 32 v) =
      if ∃ i, aesKeyScheduleWordWires size entry i=v then 1 else 0 := by
  by_cases hv : ∃ i, aesKeyScheduleWordWires size entry i=v
  · rw [ite_eq_left hv]
    obtain ⟨i,hi⟩ := hv
    simp only [aesKeySchedulePlainWordQubo]
    rw [←hi,pullback_primary_linear_at_injective _ _ _ _
      (aes_key_schedule_word_wires_injective size entry),aes_word_xor_linear_coefficient_layout]
    have h96 : (inputIndex 96 32 i).val < 96 := i.isLt
    simp only [h96,↓reduceIte]
  · simp only [aesKeySchedulePlainWordQubo,
      pullback_primary_linear_outside_image _ _ _ _ _ _ hv,ite_eq_right hv]

theorem aes_key_schedule_word_wire_mem_iff (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    (∃ wire : Fin 96, aesKeyScheduleWordWires size entry wire=v) ↔
    aesSourceKeyGroupIndex size entry = v.val/32 ∨
      aesSourceKeyGroupIndex size entry = v.val/32+1 ∨
      aesSourceKeyGroupIndex size entry = v.val/32+aesKeyWords size := by
  constructor
  · rintro ⟨wire,hw⟩
    exact aes_key_schedule_word_wire_incidence size entry wire v hw
  · intro h
    have hm : v.val%32 < 32 := Nat.mod_lt _ (by decide)
    rcases h with h | h | h
    · refine ⟨⟨64+v.val%32,by omega⟩,?_⟩
      apply Fin.ext
      simp only [aesKeyScheduleWordWires]
      split_ifs
      all_goals simp only [aesKeyTraceIndex]
      all_goals omega
    · refine ⟨⟨v.val%32,by omega⟩,?_⟩
      apply Fin.ext
      simp only [aesKeyScheduleWordWires]
      split_ifs
      all_goals simp only [aesKeyTraceIndex]
      all_goals omega
    · refine ⟨⟨32+v.val%32,by omega⟩,?_⟩
      apply Fin.ext
      simp only [aesKeyScheduleWordWires]
      split_ifs
      all_goals simp only [aesKeyTraceIndex]
      all_goals omega

def aesKeySchedulePlainEntries (size : AesKeySize) : List (AesSourceKeyGroupEntry size) :=
  (aesSourceKeyGroupedProgram size).filter (fun entry => decide
    (aesSourceKeyGroupIndex size entry % aesKeyWords size ≠ 0 ∧
      ¬ (6 < aesKeyWords size ∧ aesSourceKeyGroupIndex size entry % aesKeyWords size = 4)))

/-- The actual ordinary-word branch, without importing a byte gadget's coefficients. -/
theorem aes_key_schedule_plain_word_constraint_exact {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (entry : AesSourceKeyGroupEntry size)
    (hentry : entry ∈ aesKeySchedulePlainEntries size) :
    aesKeyScheduleWordConstraint q he size entry =
      pullbackCompiledConstraint (aesKeyScheduleWordWires size entry) aesKeyPlainWordConstraint := by
  have hh := of_decide_eq_true (List.mem_filter.mp hentry).2
  unfold aesKeyScheduleWordConstraint
  have hw : aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size entry) =
      aesKeyPlainWordConstraint := by
    simp only [aesKeyGeneratedWordConstraint,ite_eq_right hh.1,ite_eq_right hh.2]
  rw [hw]

/-- Sum of the actual ordinary-word constraints' contributions to a shared logical diagonal. -/
def aesKeySchedulePlainLogicalDiagonalSum (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) : Int :=
  ((aesKeySchedulePlainEntries size).map (fun entry =>
    (aesKeySchedulePlainWordQubo size entry).linear (inputIndex _ 32 v))).sum

theorem aes_key_schedule_plain_logical_diagonal_sum_count (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    aesKeySchedulePlainLogicalDiagonalSum size v =
      (((aesKeySchedulePlainEntries size).filter (fun entry => decide
        (∃ wire : Fin 96, aesKeyScheduleWordWires size entry wire=v))).length : Int) := by
  unfold aesKeySchedulePlainLogicalDiagonalSum
  simp only [aes_key_schedule_plain_word_logical_diagonal]
  generalize aesKeySchedulePlainEntries size = entries
  induction entries with
  | nil => rfl
  | cons e es ih =>
    by_cases h : ∃ wire : Fin 96, aesKeyScheduleWordWires size e wire=v
    · simp [h,ih,Int.add_comm]
    · simp [h,ih]

/-- Shared coefficients add: up to three unit contributions can reach this diagonal. -/
theorem aes_key_schedule_plain_logical_diagonal_sum_bound (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    0 ≤ aesKeySchedulePlainLogicalDiagonalSum size v ∧
      aesKeySchedulePlainLogicalDiagonalSum size v ≤ 3 := by
  rw [aes_key_schedule_plain_logical_diagonal_sum_count]
  have hs : List.Sublist
      ((aesKeySchedulePlainEntries size).filter (fun entry => decide
        (∃ wire : Fin 96, aesKeyScheduleWordWires size entry wire=v)))
      (aesKeyScheduleWireEntries size v) := by
    unfold aesKeySchedulePlainEntries aesKeyScheduleWireEntries
    exact List.Sublist.filter _ List.filter_sublist
  have hl := hs.length_le.trans (aes_key_schedule_wire_multiplicity_le_three size v)
  exact ⟨Int.natCast_nonneg _,by omega⟩

/-- Three contributions really meet: output Nk+1, previous input Nk+2, base input 2*Nk+1. -/
theorem aes_key_schedule_plain_logical_diagonal_sum_attained (size : AesKeySize) :
    aesKeySchedulePlainLogicalDiagonalSum size
      ⟨32*(aesKeyWords size+1),by cases size <;> decide⟩ = 3 := by
  rw [aes_key_schedule_plain_logical_diagonal_sum_count]
  unfold aesKeySchedulePlainEntries
  simp only [aes_key_schedule_word_wire_mem_iff]
  cases size <;> decide +kernel

end CryptoQUBO
