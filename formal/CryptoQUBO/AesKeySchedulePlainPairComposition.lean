module
public import CryptoQUBO.AesKeySchedulePlainMergedDiagonal
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def quadraticCrossCoefficient {n : Nat} (q : Quadratic n) (i j : Fin n) : Int :=
  if i.val < j.val then q.pair i j else q.pair j i

theorem coefficient_two_join_input {n m : Nat} (i j : Fin n) :
    joinAssignment (coefficientTwoAssignment i j) (coefficientZeroAssignment m) =
      coefficientTwoAssignment (inputIndex n m i) (inputIndex n m j) := by
  funext k
  have hi := i.isLt
  have hj := j.isLt
  simp only [joinAssignment,coefficientTwoAssignment,coefficientZeroAssignment,inputIndex]
  split
  · simp only [Fin.ext_iff]
  · next h =>
    have hki : k.val ≠ i.val := by omega
    have hkj : k.val ≠ j.val := by omega
    simp [Fin.ext_iff,hki,hkj]

theorem quadratic_coefficient_two_distinct_eval {n : Nat} (q : Quadratic n)
    (i j : Fin n) (hne : i ≠ j) :
    q.eval (coefficientTwoAssignment i j) =
      q.constant+q.linear i+q.linear j+quadraticCrossCoefficient q i j := by
  by_cases hij : i.val < j.val
  · rw [quadratic_coefficient_two_eval _ _ _ hij]
    simp only [quadraticCrossCoefficient,hij,↓reduceIte]
  · have hji : j.val < i.val := by
      have hval : i.val ≠ j.val := fun h => hne (Fin.ext h)
      omega
    have hs : coefficientTwoAssignment i j = coefficientTwoAssignment j i := by
      funext k
      simp only [coefficientTwoAssignment,or_comm]
    rw [hs,quadratic_coefficient_two_eval _ _ _ hji]
    simp only [quadraticCrossCoefficient,hij,↓reduceIte]
    omega

/-- Shared logical pair coefficients add in the actual family compiler. -/
theorem constraint_family_logical_pair_cons {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i j : Fin n) (hij : i.val < j.val) :
    (constraintFamilyQubo (c::cs)).pair
        (inputIndex n (constraintFamilyAuxiliaryCount (c::cs)) i)
        (inputIndex n (constraintFamilyAuxiliaryCount (c::cs)) j) =
      c.qubo.pair (inputIndex n c.auxiliaryCount i) (inputIndex n c.auxiliaryCount j) +
      (constraintFamilyQubo cs).pair (inputIndex n (constraintFamilyAuxiliaryCount cs) i)
        (inputIndex n (constraintFamilyAuxiliaryCount cs) j) := by
  have h := constraint_family_qubo_join c cs (coefficientTwoAssignment i j)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_zero_join,coefficient_two_join_input,coefficient_two_join_input,
    coefficient_two_join_input] at h
  rw [quadratic_coefficient_two_eval (constraintFamilyQubo (c::cs))
      (inputIndex n _ i) (inputIndex n _ j) hij,
    quadratic_coefficient_two_eval c.qubo (inputIndex n _ i) (inputIndex n _ j) hij,
    quadratic_coefficient_two_eval (constraintFamilyQubo cs) (inputIndex n _ i) (inputIndex n _ j) hij,
    constraint_family_constant_cons,constraint_family_logical_linear_cons,
    constraint_family_logical_linear_cons] at h
  omega

theorem constraint_family_logical_pair_sum {n : Nat}
    (cs : List (CompiledConstraint n)) (i j : Fin n) (hij : i.val < j.val) :
    (constraintFamilyQubo cs).pair (inputIndex n (constraintFamilyAuxiliaryCount cs) i)
        (inputIndex n (constraintFamilyAuxiliaryCount cs) j) =
      (cs.map (fun c => c.qubo.pair (inputIndex n c.auxiliaryCount i)
        (inputIndex n c.auxiliaryCount j))).sum := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    rw [constraint_family_logical_pair_cons _ _ _ _ hij,ih]
    rfl

/-- Injective pullbacks retain the sorted coefficient even when logical order reverses. -/
theorem pullback_primary_pair_at_injective (n k m : Nat) (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+m)) (i j : Fin k)
    (hij : (w i).val < (w j).val) :
    (pullbackPrimaryQubo n k m w q).pair (inputIndex n m (w i)) (inputIndex n m (w j)) =
      quadraticCrossCoefficient q (inputIndex k m i) (inputIndex k m j) := by
  have hne : i ≠ j := by intro h; subst j; omega
  have hne' : inputIndex k m i ≠ inputIndex k m j := by
    intro h
    have hv := congrArg (fun u : Fin (k+m) => u.val) h
    exact hne (Fin.ext hv)
  have ha : (fun u => coefficientTwoAssignment (w i) (w j) (w u)) =
      coefficientTwoAssignment i j := by
    funext u
    simp only [coefficientTwoAssignment,hw.eq_iff]
  have h := pullback_primary_qubo_eval n k m w q
    (coefficientTwoAssignment (w i) (w j)) (coefficientZeroAssignment m)
  rw [ha,coefficient_two_join_input,coefficient_two_join_input,
    quadratic_coefficient_two_eval (pullbackPrimaryQubo n k m w q)
      (inputIndex n m (w i)) (inputIndex n m (w j)) hij,
    quadratic_coefficient_two_distinct_eval _ _ _ hne',pullback_primary_constant_coefficient,
    pullback_primary_linear_at_injective _ _ _ _ hw,
    pullback_primary_linear_at_injective _ _ _ _ hw] at h
  omega

theorem coefficient_one_join_aux {n m : Nat} (i : Fin m) :
    joinAssignment (coefficientZeroAssignment n) (coefficientOneAssignment i) =
      coefficientOneAssignment (auxIndex n m i) := by
  funext k
  simp only [joinAssignment,coefficientZeroAssignment,coefficientOneAssignment,auxIndex]
  split
  · next h =>
    have hne : k.val ≠ n+i.val := by omega
    simp [Fin.ext_iff,hne]
  · next h =>
    simp only [Fin.ext_iff]
    congr 1
    apply propext
    omega

/-- A fresh auxiliary diagonal is copied from its owning constraint, not summed over neighbors. -/
theorem constraint_family_auxiliary_linear_head {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i : Fin c.auxiliaryCount) :
    (constraintFamilyQubo (c::cs)).linear
        (auxIndex n (constraintFamilyAuxiliaryCount (c::cs))
          (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)) =
      c.qubo.linear (auxIndex n c.auxiliaryCount i) := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientOneAssignment i) (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_one_join_input,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    quadratic_coefficient_zero_eval,constraint_family_constant_cons] at h
  omega

theorem pullback_primary_pair_outside_left (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (i j : Fin n) (hij : i.val < j.val)
    (hi : ¬∃ u, w u=i) :
    (pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (inputIndex n m j) = 0 := by
  have ha : (fun u => coefficientTwoAssignment i j (w u)) =
      (fun u => coefficientOneAssignment j (w u)) := by
    funext u
    have hn : w u ≠ i := fun h => hi ⟨u,h⟩
    simp [coefficientTwoAssignment,coefficientOneAssignment,hn]
  have h2 := pullback_primary_qubo_eval n k m w q
    (coefficientTwoAssignment i j) (coefficientZeroAssignment m)
  have h1 := pullback_primary_qubo_eval n k m w q
    (coefficientOneAssignment j) (coefficientZeroAssignment m)
  rw [ha,coefficient_two_join_input] at h2
  rw [coefficient_one_join_input] at h1
  have h := h2.trans h1.symm
  rw [quadratic_coefficient_two_eval (pullbackPrimaryQubo n k m w q)
      (inputIndex n m i) (inputIndex n m j) hij,quadratic_coefficient_one_eval,
    pullback_primary_linear_outside_image _ _ _ _ _ _ hi] at h
  omega

theorem pullback_primary_pair_outside_right (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (i j : Fin n) (hij : i.val < j.val)
    (hj : ¬∃ u, w u=j) :
    (pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (inputIndex n m j) = 0 := by
  have ha : (fun u => coefficientTwoAssignment i j (w u)) =
      (fun u => coefficientOneAssignment i (w u)) := by
    funext u
    have hn : w u ≠ j := fun h => hj ⟨u,h⟩
    simp [coefficientTwoAssignment,coefficientOneAssignment,hn]
  have h2 := pullback_primary_qubo_eval n k m w q
    (coefficientTwoAssignment i j) (coefficientZeroAssignment m)
  have h1 := pullback_primary_qubo_eval n k m w q
    (coefficientOneAssignment i) (coefficientZeroAssignment m)
  rw [ha,coefficient_two_join_input] at h2
  rw [coefficient_one_join_input] at h1
  have h := h2.trans h1.symm
  rw [quadratic_coefficient_two_eval (pullbackPrimaryQubo n k m w q)
      (inputIndex n m i) (inputIndex n m j) hij,quadratic_coefficient_one_eval,
    pullback_primary_linear_outside_image _ _ _ _ _ _ hj] at h
  omega

theorem aes_word_xor_primary_pair_bound (i j : Fin 96) (hij : i.val < j.val) :
    (aesWordXorQubo.pair (inputIndex 96 32 i) (inputIndex 96 32 j)).natAbs ≤ 2 ∧
    (aesWordXorQubo.pair (inputIndex 96 32 i) (inputIndex 96 32 j) ≠ 0 →
      i.val%32=j.val%32) := by
  have hi := i.isLt
  have hj := j.isLt
  rw [aes_word_xor_pair_coefficient_layout]
  simp only [inputIndex,hij,true_and,hi,hj,↓reduceIte]
  by_cases hr : i.val%32=j.val%32
  · simp only [hr,↓reduceIte]
    constructor
    · split_ifs <;> decide
    · intro _; trivial
  · simp only [hr,↓reduceIte]
    constructor
    · decide
    · intro h; exact False.elim (h rfl)

theorem aes_word_xor_primary_cross_bound (i j : Fin 96) (hne : i≠j) :
    (quadraticCrossCoefficient aesWordXorQubo (inputIndex 96 32 i) (inputIndex 96 32 j)).natAbs ≤ 2 ∧
    (quadraticCrossCoefficient aesWordXorQubo (inputIndex 96 32 i) (inputIndex 96 32 j) ≠ 0 →
      i.val%32=j.val%32 ∧ i.val/32≠j.val/32) := by
  have hv : i.val≠j.val := fun h => hne (Fin.ext h)
  by_cases hij : i.val<j.val
  · have h := aes_word_xor_primary_pair_bound i j hij
    have ho : (inputIndex 96 32 i).val < (inputIndex 96 32 j).val := hij
    simp only [quadraticCrossCoefficient,ho,↓reduceIte]
    refine ⟨h.1,?_⟩
    intro hn
    have hr := h.2 hn
    exact ⟨hr,by omega⟩
  · have hji : j.val<i.val := by omega
    have h := aes_word_xor_primary_pair_bound j i hji
    have ho : ¬(inputIndex 96 32 i).val < (inputIndex 96 32 j).val := hij
    simp only [quadraticCrossCoefficient,ho,↓reduceIte]
    refine ⟨h.1,?_⟩
    intro hn
    have hr := h.2 hn
    exact ⟨hr.symm,by omega⟩

theorem aes_key_schedule_word_wire_word_separation (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (a b : Fin 96)
    (hab : a.val/32≠b.val/32) :
    (aesKeyScheduleWordWires size entry a).val/32 ≠
      (aesKeyScheduleWordWires size entry b).val/32 := by
  have hk : 4 ≤ aesKeyWords size := by cases size <;> decide
  have he := aes_source_key_group_index_bounds size entry
  have ha := a.isLt
  have hb := b.isLt
  intro h
  simp only [aesKeyScheduleWordWires] at h
  split_ifs at h <;> simp only [aesKeyTraceIndex] at h <;> omega

theorem aes_key_schedule_plain_pair_bound_support (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (i j : Fin (aesExpandedWordCount size*32))
    (hij : i.val<j.val) :
    ((aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j)).natAbs ≤ 2 ∧
    ((aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j) ≠ 0 →
      i.val/32≠j.val/32 ∧ (∃ u, aesKeyScheduleWordWires size entry u=i) ∧
        (∃ u, aesKeyScheduleWordWires size entry u=j)) := by
  by_cases hi : ∃ u, aesKeyScheduleWordWires size entry u=i
  · by_cases hj : ∃ u, aesKeyScheduleWordWires size entry u=j
    · obtain ⟨u,hu⟩ := hi
      obtain ⟨v,hv⟩ := hj
      have ho : (aesKeyScheduleWordWires size entry u).val <
          (aesKeyScheduleWordWires size entry v).val := by simpa only [hu,hv] using hij
      have hne : u≠v := by intro h; subst v; omega
      have ht := pullback_primary_pair_at_injective _ _ 32 _
        (aes_key_schedule_word_wires_injective size entry) aesWordXorQubo u v ho
      rw [hu,hv] at ht
      change (aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j) = _ at ht
      rw [ht]
      have hl := aes_word_xor_primary_cross_bound u v hne
      refine ⟨hl.1,?_⟩
      intro hn
      have hs := aes_key_schedule_word_wire_word_separation size entry u v (hl.2 hn).2
      rw [hu,hv] at hs
      exact ⟨hs,⟨u,hu⟩,⟨v,hv⟩⟩
    · have hz := pullback_primary_pair_outside_right _ _ 32
        (aesKeyScheduleWordWires size entry) aesWordXorQubo i j hij hj
      change (aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j)=0 at hz
      rw [hz]
      exact ⟨by decide,fun h => False.elim (h rfl)⟩
  · have hz := pullback_primary_pair_outside_left _ _ 32
      (aesKeyScheduleWordWires size entry) aesWordXorQubo i j hij hi
    change (aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j)=0 at hz
    rw [hz]
    exact ⟨by decide,fun h => False.elim (h rfl)⟩

theorem aes_key_schedule_incident_word_cases (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (i : Fin (aesExpandedWordCount size*32))
    (hi : ∃ u, aesKeyScheduleWordWires size entry u=i) :
    i.val/32 = aesSourceKeyGroupIndex size entry-1 ∨
      i.val/32 = aesSourceKeyGroupIndex size entry-aesKeyWords size ∨
        i.val/32 = aesSourceKeyGroupIndex size entry := by
  have h := (aes_key_schedule_word_wire_mem_iff size entry i).mp hi
  have he := aes_source_key_group_index_bounds size entry
  rcases h with h | h | h <;> omega

/-- Nonzero logical-pair contributions have unique ownership in the actual source program. -/
theorem aes_key_schedule_plain_nonzero_pair_unique (size : AesKeySize)
    (e f : AesSourceKeyGroupEntry size) (i j : Fin (aesExpandedWordCount size*32))
    (hij : i.val<j.val)
    (he : (aesKeySchedulePlainWordQubo size e).pair (inputIndex _ 32 i) (inputIndex _ 32 j) ≠ 0)
    (hf : (aesKeySchedulePlainWordQubo size f).pair (inputIndex _ 32 i) (inputIndex _ 32 j) ≠ 0) :
    aesSourceKeyGroupIndex size e = aesSourceKeyGroupIndex size f := by
  have se := (aes_key_schedule_plain_pair_bound_support size e i j hij).2 he
  have sf := (aes_key_schedule_plain_pair_bound_support size f i j hij).2 hf
  have hpq : i.val/32<j.val/32 := by omega
  exact aes_key_schedule_distinct_word_pair_unique size e f _ _ hpq
    (aes_key_schedule_incident_word_cases size e i se.2.1)
    (aes_key_schedule_incident_word_cases size e j se.2.2)
    (aes_key_schedule_incident_word_cases size f i sf.2.1)
    (aes_key_schedule_incident_word_cases size f j sf.2.2)

def aesKeySchedulePlainNonzeroPairEntries (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32)) : List (AesSourceKeyGroupEntry size) :=
  (aesKeySchedulePlainEntries size).filter (fun entry => decide
    ((aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j) ≠ 0))

theorem aes_key_schedule_plain_nonzero_pair_count (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    (aesKeySchedulePlainNonzeroPairEntries size i j).length ≤ 1 := by
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  have hs : List.Sublist (aesKeySchedulePlainNonzeroPairEntries size i j)
      (aesSourceKeyGroupedProgram size) := by
    unfold aesKeySchedulePlainNonzeroPairEntries aesKeySchedulePlainEntries
    exact List.Sublist.trans List.filter_sublist List.filter_sublist
  have hd := List.Nodup.sublist (List.Sublist.map (aesSourceKeyGroupIndex size) hs) hn
  cases hl : aesKeySchedulePlainNonzeroPairEntries size i j with
  | nil => exact Nat.zero_le _
  | cons first rest =>
    have hm : first ∈ aesKeySchedulePlainNonzeroPairEntries size i j := by
      rw [hl]; exact List.mem_cons_self
    have hf := of_decide_eq_true (List.mem_filter.mp hm).2
    have hc : ((aesKeySchedulePlainNonzeroPairEntries size i j).map
        (aesSourceKeyGroupIndex size)) ⊆ [aesSourceKeyGroupIndex size first] := by
      intro value hv
      obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hv
      have hn := of_decide_eq_true (List.mem_filter.mp he).2
      exact List.mem_singleton.mpr (aes_key_schedule_plain_nonzero_pair_unique size entry first i j hij hn hf)
    have hb := hd.length_le_of_subset hc
    rw [hl] at hb
    simpa only [List.length_map,List.length_cons,List.length_nil] using hb

theorem aes_key_schedule_plain_merged_logical_pair_sum (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    (aesKeySchedulePlainMergedQubo size).pair
        (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) i)
        (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) j) =
      ((aesKeySchedulePlainEntries size).map (fun entry =>
        (aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j))).sum := by
  rw [aesKeySchedulePlainMergedQubo,constraint_family_logical_pair_sum _ _ _ hij]
  simp only [aesKeySchedulePlainConstraints,List.map_map,Function.comp_def,
    pullbackCompiledConstraint,aesKeyPlainWordConstraint,aesKeySchedulePlainWordQubo]

/-- At most one ordinary-word constraint contributes, so the actual merged logical pair is at most2. -/
theorem aes_key_schedule_plain_merged_logical_pair_bound (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((aesKeySchedulePlainMergedQubo size).pair
      (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) i)
      (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) j)).natAbs ≤ 2 := by
  rw [aes_key_schedule_plain_merged_logical_pair_sum _ _ _ hij]
  let value := fun entry =>
    (aesKeySchedulePlainWordQubo size entry).pair (inputIndex _ 32 i) (inputIndex _ 32 j)
  have hfilter (es : List (AesSourceKeyGroupEntry size)) :
      (es.map value).sum = ((es.filter (fun e => decide (value e≠0))).map value).sum := by
    induction es with
    | nil => rfl
    | cons e es ih =>
      by_cases h : value e=0 <;> simp [h,ih]
  rw [hfilter]
  change (((aesKeySchedulePlainNonzeroPairEntries size i j).map value).sum).natAbs ≤ 2
  have hb := aes_key_schedule_plain_nonzero_pair_count size i j hij
  cases hl : aesKeySchedulePlainNonzeroPairEntries size i j with
  | nil => simp only [List.map_nil,List.sum_nil]; decide
  | cons e es =>
    rw [hl] at hb
    have he : es=[] := List.eq_nil_of_length_eq_zero (by simp only [List.length_cons] at hb; omega)
    subst es
    simpa only [List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,Int.add_zero] using
      (aes_key_schedule_plain_pair_bound_support size e i j hij).1


theorem pullback_primary_auxiliary_linear (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (i : Fin m) :
    (pullbackPrimaryQubo n k m w q).linear (auxIndex n m i) =
      q.linear (auxIndex k m i) := by
  have h := pullback_primary_qubo_eval n k m w q
    (coefficientZeroAssignment n) (coefficientOneAssignment i)
  change (pullbackPrimaryQubo n k m w q).eval
      (joinAssignment (coefficientZeroAssignment n) (coefficientOneAssignment i)) =
    q.eval (joinAssignment (coefficientZeroAssignment k) (coefficientOneAssignment i)) at h
  rw [coefficient_one_join_aux,coefficient_one_join_aux,
    quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    pullback_primary_constant_coefficient] at h
  omega

theorem constraint_family_auxiliary_linear_tail {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i : Fin (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).linear
        (auxIndex n (constraintFamilyAuxiliaryCount (c::cs))
          (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)) =
      (constraintFamilyQubo cs).linear (auxIndex n (constraintFamilyAuxiliaryCount cs) i) := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment i)
  rw [coefficient_one_join_aux,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_zero_eval,
    quadratic_coefficient_one_eval,constraint_family_constant_cons] at h
  omega

/-- Private diagonals retain their owning bound under the actual family compiler. -/
theorem constraint_family_auxiliary_linear_bound {n : Nat} (cs : List (CompiledConstraint n))
    (hb : ∀ c∈cs, ∀ i : Fin c.auxiliaryCount, (c.qubo.linear (auxIndex n c.auxiliaryCount i)).natAbs ≤ 4) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount cs),
      ((constraintFamilyQubo cs).linear (auxIndex n (constraintFamilyAuxiliaryCount cs) i)).natAbs ≤ 4 := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    intro i
    by_cases hi : i.val < c.auxiliaryCount
    · let u : Fin c.auxiliaryCount := ⟨i.val,hi⟩
      have he : i = inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := by rfl
      rw [he,constraint_family_auxiliary_linear_head]
      exact hb c (by simp) u
    · let u : Fin (constraintFamilyAuxiliaryCount cs) := ⟨i.val-c.auxiliaryCount,by have h:=i.isLt; change i.val<c.auxiliaryCount+constraintFamilyAuxiliaryCount cs at h; omega⟩
      have he : i = auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := by apply Fin.ext; simp only [auxIndex,u]; omega
      rw [he,constraint_family_auxiliary_linear_tail]
      exact ih (fun d hd => hb d (by simp [hd])) u

theorem pullback_compiled_constraint_auxiliary_bound {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k)
    (hb : ∀ i : Fin c.auxiliaryCount, (c.qubo.linear (auxIndex k c.auxiliaryCount i)).natAbs≤4) :
    ∀ i : Fin (pullbackCompiledConstraint w c).auxiliaryCount,
      ((pullbackCompiledConstraint w c).qubo.linear
        (auxIndex n (pullbackCompiledConstraint w c).auxiliaryCount i)).natAbs≤4 := by
  intro i
  change Fin c.auxiliaryCount at i
  change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).linear
    (auxIndex n c.auxiliaryCount i)).natAbs≤4
  rw [pullback_primary_auxiliary_linear]
  exact hb i

theorem pullback_compiled_constraint_auxiliary_attained {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k)
    (hc : ∃ i : Fin c.auxiliaryCount, c.qubo.linear (auxIndex k c.auxiliaryCount i)=4) :
    ∃ i : Fin (pullbackCompiledConstraint w c).auxiliaryCount,
      (pullbackCompiledConstraint w c).qubo.linear
        (auxIndex n (pullbackCompiledConstraint w c).auxiliaryCount i)=4 := by
  obtain ⟨i,hi⟩ := hc
  refine ⟨i,?_⟩
  change (pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).linear
    (auxIndex n c.auxiliaryCount i)=4
  rw [pullback_primary_auxiliary_linear]
  exact hi

theorem aes_key_schedule_plain_merged_auxiliary_bound (size : AesKeySize) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)),
      ((aesKeySchedulePlainMergedQubo size).linear
        (auxIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) i)).natAbs ≤ 4 := by
  apply constraint_family_auxiliary_linear_bound (aesKeySchedulePlainConstraints size)
  intro c hc i
  obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
  have hb : ∀ j : Fin aesKeyPlainWordConstraint.auxiliaryCount,
      (aesKeyPlainWordConstraint.qubo.linear (auxIndex 96 aesKeyPlainWordConstraint.auxiliaryCount j)).natAbs≤4 := by
    dsimp only [aesKeyPlainWordConstraint]
    exact fun j => aes_word_xor_coefficient_bounds_attained.1 (auxIndex 96 32 j)
  exact pullback_compiled_constraint_auxiliary_bound (aesKeyScheduleWordWires size entry)
    aesKeyPlainWordConstraint hb i

theorem aes_key_schedule_plain_entries_nonempty (size : AesKeySize) :
    aesKeySchedulePlainEntries size ≠ [] := by
  cases size <;> decide +kernel


theorem constraint_family_auxiliary_attained {n : Nat} (cs : List (CompiledConstraint n))
    (hn : cs≠[])
    (hc : ∀ c∈cs, ∃ i : Fin c.auxiliaryCount, c.qubo.linear (auxIndex n c.auxiliaryCount i)=4) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount cs),
      (constraintFamilyQubo cs).linear (auxIndex n (constraintFamilyAuxiliaryCount cs) i)=4 := by
  cases cs with
  | nil => exact False.elim (hn rfl)
  | cons c cs =>
    obtain ⟨i,hi⟩ := hc c (by simp)
    refine ⟨inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i,?_⟩
    rw [constraint_family_auxiliary_linear_head]
    exact hi


theorem aes_key_schedule_plain_merged_auxiliary_attained (size : AesKeySize) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)),
      (aesKeySchedulePlainMergedQubo size).linear
        (auxIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) i) = 4 := by
  apply constraint_family_auxiliary_attained (aesKeySchedulePlainConstraints size)
  · intro h
    dsimp only [aesKeySchedulePlainConstraints] at h
    exact aes_key_schedule_plain_entries_nonempty size (List.map_eq_nil_iff.mp h)
  · intro c hc
    obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
    apply pullback_compiled_constraint_auxiliary_attained (aesKeyScheduleWordWires size entry)
      aesKeyPlainWordConstraint
    dsimp only [aesKeyPlainWordConstraint]
    refine ⟨(0 : Fin 32), ?_⟩
    rw [aes_word_xor_linear_coefficient_layout]
    rfl

/-- Every actual diagonal is bounded by4, with a fresh carry diagonal attaining4. -/
theorem aes_key_schedule_plain_merged_diagonal_bound_attained (size : AesKeySize) :
    (∀ i, ((aesKeySchedulePlainMergedQubo size).linear i).natAbs ≤ 4) ∧
      (∃ i, (aesKeySchedulePlainMergedQubo size).linear i = 4) := by
  constructor
  · have hl (u : Fin (aesExpandedWordCount size*32)) :
        ((aesKeySchedulePlainMergedQubo size).linear
          (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) u)).natAbs≤4 := by
      have hb := (aes_key_schedule_plain_merged_logical_bound_attained size).1 u
      have hv := Int.eq_natAbs_of_nonneg hb.1
      omega
    exact Fin.addCases hl (aes_key_schedule_plain_merged_auxiliary_bound size)
  · obtain ⟨i,hi⟩ := aes_key_schedule_plain_merged_auxiliary_attained size
    exact ⟨_,hi⟩

end CryptoQUBO
