module
public import CryptoQUBO.AesKeySchedulePlainPairComposition
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

theorem coefficient_one_join_both {n m : Nat} (i : Fin n) (j : Fin m) :
    joinAssignment (coefficientOneAssignment i) (coefficientOneAssignment j) =
      coefficientTwoAssignment (inputIndex n m i) (auxIndex n m j) := by
  funext k
  have hi := i.isLt
  simp only [joinAssignment,coefficientOneAssignment,coefficientTwoAssignment,inputIndex,auxIndex]
  split
  · next h =>
    have hn : k.val ≠ n+j.val := by omega
    simp [Fin.ext_iff,hn]
  · next h =>
    have hn : k.val ≠ i.val := by omega
    simp only [Fin.ext_iff,hn,false_or]
    congr 1
    apply propext
    omega

theorem coefficient_two_join_aux {n m : Nat} (i j : Fin m) :
    joinAssignment (coefficientZeroAssignment n) (coefficientTwoAssignment i j) =
      coefficientTwoAssignment (auxIndex n m i) (auxIndex n m j) := by
  funext k
  simp only [joinAssignment,coefficientZeroAssignment,coefficientTwoAssignment,auxIndex]
  split
  · next h =>
    have hi : k.val ≠ n+i.val := by omega
    have hj : k.val ≠ n+j.val := by omega
    simp [Fin.ext_iff,hi,hj]
  · next h =>
    simp only [Fin.ext_iff]
    congr 1
    apply propext
    omega

theorem constraint_family_mixed_pair_head {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i : Fin n) (j : Fin c.auxiliaryCount) :
    (constraintFamilyQubo (c::cs)).pair (inputIndex n _ i)
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (inputIndex n _ i) (auxIndex n _ j) := by
  have h := constraint_family_qubo_join c cs (coefficientOneAssignment i)
    (coefficientOneAssignment j) (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_one_join_input,coefficient_one_join_both,coefficient_one_join_both,
    coefficient_one_join_input] at h
  have ho : (inputIndex n (constraintFamilyAuxiliaryCount (c::cs)) i).val <
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  have hc : (inputIndex n c.auxiliaryCount i).val < (auxIndex n c.auxiliaryCount j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hc,
    quadratic_coefficient_one_eval,constraint_family_constant_cons,
    constraint_family_logical_linear_cons,constraint_family_auxiliary_linear_head] at h
  simp only [constraintFamilyAuxiliaryCount] at h ⊢
  omega

theorem constraint_family_mixed_pair_tail {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i : Fin n) (j : Fin (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).pair (inputIndex n _ i)
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)) =
      (constraintFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j) := by
  have h := constraint_family_qubo_join c cs (coefficientOneAssignment i)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment j)
  rw [coefficient_one_join_aux,coefficient_one_join_both,coefficient_one_join_input,
    coefficient_one_join_both] at h
  have ho : (inputIndex n (constraintFamilyAuxiliaryCount (c::cs)) i).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  have ht : (inputIndex n (constraintFamilyAuxiliaryCount cs) i).val <
      (auxIndex n (constraintFamilyAuxiliaryCount cs) j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_one_eval,
    quadratic_coefficient_two_eval _ _ _ ht,constraint_family_constant_cons,
    constraint_family_logical_linear_cons,constraint_family_auxiliary_linear_tail] at h
  simp only [constraintFamilyAuxiliaryCount] at h ⊢
  omega

theorem constraint_family_auxiliary_pair_head {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i j : Fin c.auxiliaryCount) (hij : i.val<j.val) :
    (constraintFamilyQubo (c::cs)).pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (auxIndex n _ i) (auxIndex n _ j) := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientTwoAssignment i j) (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_two_join_input,coefficient_two_join_aux,coefficient_two_join_aux,
    coefficient_zero_join] at h
  have ho : (auxIndex n (constraintFamilyAuxiliaryCount (c::cs))
      (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)).val := by
    simp only [auxIndex,inputIndex]; omega
  have hc : (auxIndex n c.auxiliaryCount i).val < (auxIndex n c.auxiliaryCount j).val := by
    simp only [auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hc,
    quadratic_coefficient_zero_eval,constraint_family_constant_cons,
    constraint_family_auxiliary_linear_head,constraint_family_auxiliary_linear_head] at h
  simp only [constraintFamilyAuxiliaryCount] at h ⊢
  omega

theorem constraint_family_auxiliary_pair_tail {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i j : Fin (constraintFamilyAuxiliaryCount cs))
    (hij : i.val<j.val) :
    (constraintFamilyQubo (c::cs)).pair
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)) =
      (constraintFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j) := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientTwoAssignment i j)
  rw [coefficient_two_join_aux,coefficient_zero_join,coefficient_two_join_aux,
    coefficient_two_join_aux] at h
  have ho : (auxIndex n (constraintFamilyAuxiliaryCount (c::cs))
      (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)).val := by
    simp only [auxIndex]; omega
  have ht : (auxIndex n (constraintFamilyAuxiliaryCount cs) i).val <
      (auxIndex n (constraintFamilyAuxiliaryCount cs) j).val := by simp only [auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_zero_eval,
    quadratic_coefficient_two_eval _ _ _ ht,constraint_family_constant_cons,
    constraint_family_auxiliary_linear_tail,constraint_family_auxiliary_linear_tail] at h
  simp only [constraintFamilyAuxiliaryCount] at h ⊢
  omega

theorem constraint_family_cross_owner_pair_zero {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (i : Fin c.auxiliaryCount)
    (j : Fin (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)) = 0 := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientOneAssignment i) (coefficientOneAssignment j)
  rw [coefficient_one_join_both,coefficient_two_join_aux,coefficient_one_join_aux,
    coefficient_one_join_aux] at h
  have ho : (auxIndex n (constraintFamilyAuxiliaryCount (c::cs))
      (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_one_eval,
    quadratic_coefficient_one_eval,constraint_family_constant_cons,
    constraint_family_auxiliary_linear_head,constraint_family_auxiliary_linear_tail] at h
  simp only [constraintFamilyAuxiliaryCount] at h ⊢
  omega


/-- A logical/private pair is inherited from the unique owner of the private wire. -/
theorem constraint_family_mixed_pair_bound {n : Nat} (cs : List (CompiledConstraint n))
    (hb : ∀ c∈cs, ∀ i : Fin n, ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4) :
    ∀ i : Fin n, ∀ j : Fin (constraintFamilyAuxiliaryCount cs),
      ((constraintFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4 := by
  induction cs with
  | nil => intro i j; exact Fin.elim0 j
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (constraintFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (constraintFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_
    · intro j
      simp only [hc]
      rw [constraint_family_mixed_pair_head]
      exact hb c (by simp) i j
    · intro j
      simp only [ht]
      rw [constraint_family_mixed_pair_tail]
      exact ih (fun d hd => hb d (by simp [hd])) i j

/-- Within-owner private pairs are copied; pairs between different owners vanish. -/
theorem constraint_family_auxiliary_pair_bound {n : Nat} (cs : List (CompiledConstraint n))
    (hb : ∀ c∈cs, ∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4) :
    ∀ i j : Fin (constraintFamilyAuxiliaryCount cs), i.val<j.val →
      ((constraintFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4 := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (constraintFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (constraintFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_ i
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        simp only [hc]
        rw [constraint_family_auxiliary_pair_head _ _ _ _ huv]
        exact hb c (by simp) u v huv
      · intro v _
        simp only [hc,ht]
        rw [constraint_family_cross_owner_pair_zero]
        decide
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        have hv := v.isLt
        change c.auxiliaryCount+u.val<v.val at huv
        omega
      · intro v huv
        have huv' : u.val<v.val := by change c.auxiliaryCount+u.val<c.auxiliaryCount+v.val at huv; omega
        simp only [ht]
        rw [constraint_family_auxiliary_pair_tail _ _ _ _ huv']
        exact ih (fun d hd => hb d (by simp [hd])) u v huv'

theorem pullback_primary_mixed_pair_at_injective (n k m : Nat) (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+m)) (i : Fin k) (j : Fin m) :
    (pullbackPrimaryQubo n k m w q).pair (inputIndex n m (w i)) (auxIndex n m j) =
      q.pair (inputIndex k m i) (auxIndex k m j) := by
  have ha : (fun u => coefficientOneAssignment (w i) (w u)) = coefficientOneAssignment i := by
    funext u; simp only [coefficientOneAssignment,hw.eq_iff]
  have h := pullback_primary_qubo_eval n k m w q (coefficientOneAssignment (w i))
    (coefficientOneAssignment j)
  rw [ha,coefficient_one_join_both,coefficient_one_join_both] at h
  have ho : (inputIndex n m (w i)).val < (auxIndex n m j).val := by
    have hi := (w i).isLt; simp only [inputIndex,auxIndex]; omega
  have hi : (inputIndex k m i).val < (auxIndex k m j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hi,
    pullback_primary_constant_coefficient,pullback_primary_linear_at_injective _ _ _ _ hw,
    pullback_primary_auxiliary_linear] at h
  omega

theorem pullback_primary_mixed_pair_outside (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (i : Fin n) (j : Fin m) (hi : ¬∃ u, w u=i) :
    (pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (auxIndex n m j) = 0 := by
  have ha : (fun u => coefficientOneAssignment i (w u)) = coefficientZeroAssignment k := by
    funext u
    have hn : w u ≠ i := fun h => hi ⟨u,h⟩
    simp only [coefficientOneAssignment,coefficientZeroAssignment,hn,decide_false]
  have h := pullback_primary_qubo_eval n k m w q (coefficientOneAssignment i)
    (coefficientOneAssignment j)
  rw [ha,coefficient_one_join_both,coefficient_one_join_aux] at h
  have ho : (inputIndex n m i).val < (auxIndex n m j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_one_eval,
    pullback_primary_constant_coefficient,pullback_primary_linear_outside_image _ _ _ _ _ _ hi,
    pullback_primary_auxiliary_linear] at h
  omega

theorem pullback_primary_auxiliary_pair (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (i j : Fin m) (hij : i.val<j.val) :
    (pullbackPrimaryQubo n k m w q).pair (auxIndex n m i) (auxIndex n m j) =
      q.pair (auxIndex k m i) (auxIndex k m j) := by
  have h := pullback_primary_qubo_eval n k m w q (coefficientZeroAssignment n)
    (coefficientTwoAssignment i j)
  change (pullbackPrimaryQubo n k m w q).eval
      (joinAssignment (coefficientZeroAssignment n) (coefficientTwoAssignment i j)) =
    q.eval (joinAssignment (coefficientZeroAssignment k) (coefficientTwoAssignment i j)) at h
  rw [coefficient_two_join_aux,coefficient_two_join_aux] at h
  have ho : (auxIndex n m i).val < (auxIndex n m j).val := by simp only [auxIndex]; omega
  have hi : (auxIndex k m i).val < (auxIndex k m j).val := by simp only [auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hi,
    pullback_primary_constant_coefficient,pullback_primary_auxiliary_linear,
    pullback_primary_auxiliary_linear] at h
  omega


theorem pullback_compiled_constraint_private_pair_bounds {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (c : CompiledConstraint k)
    (hb : ∀ i j, (c.qubo.pair i j).natAbs ≤ 4) :
    (∀ i : Fin n, ∀ j : Fin (pullbackCompiledConstraint w c).auxiliaryCount,
      ((pullbackCompiledConstraint w c).qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4) ∧
    (∀ i j : Fin (pullbackCompiledConstraint w c).auxiliaryCount, i.val<j.val →
      ((pullbackCompiledConstraint w c).qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ 4) := by
  constructor
  · intro i j
    change Fin c.auxiliaryCount at j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (inputIndex n _ i) (auxIndex n _ j)).natAbs≤4
    by_cases hi : ∃ u, w u=i
    · obtain ⟨u,rfl⟩ := hi
      rw [pullback_primary_mixed_pair_at_injective _ _ _ _ hw]
      exact hb _ _
    · rw [pullback_primary_mixed_pair_outside _ _ _ _ _ _ _ hi]
      decide
  · intro i j hij
    change Fin c.auxiliaryCount at i j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (auxIndex n _ i) (auxIndex n _ j)).natAbs≤4
    rw [pullback_primary_auxiliary_pair n k c.auxiliaryCount w c.qubo i j hij]
    exact hb _ _

/-- The actual ordinary-word entries inherit the exact accepted word-XOR bounds. -/
theorem aes_key_schedule_plain_constraint_private_pair_bounds (size : AesKeySize)
    (c : CompiledConstraint (aesExpandedWordCount size*32))
    (hc : c∈aesKeySchedulePlainConstraints size) :
    (∀ i : Fin (aesExpandedWordCount size*32), ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs ≤ 4) ∧
    (∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs ≤ 4) := by
  obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
  apply pullback_compiled_constraint_private_pair_bounds _
    (aes_key_schedule_word_wires_injective size entry) aesKeyPlainWordConstraint
  dsimp only [aesKeyPlainWordConstraint]
  exact aes_word_xor_coefficient_bounds_attained.2.1

theorem aes_key_schedule_plain_merged_mixed_pair_bound (size : AesKeySize)
    (i : Fin (aesExpandedWordCount size*32))
    (j : Fin (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size))) :
    ((aesKeySchedulePlainMergedQubo size).pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs ≤ 4 := by
  exact constraint_family_mixed_pair_bound _
    (fun c hc => (aes_key_schedule_plain_constraint_private_pair_bounds size c hc).1) i j

theorem aes_key_schedule_plain_merged_auxiliary_pair_bound (size : AesKeySize)
    (i j : Fin (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)))
    (hij : i.val<j.val) :
    ((aesKeySchedulePlainMergedQubo size).pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs ≤ 4 := by
  exact constraint_family_auxiliary_pair_bound _
    (fun c hc => (aes_key_schedule_plain_constraint_private_pair_bounds size c hc).2) i j hij

/-- All coefficients of the actual ordinary-word subfamily, including zero lower entries. -/
theorem aes_key_schedule_plain_merged_pair_bound (size : AesKeySize) :
    ∀ i j, ((aesKeySchedulePlainMergedQubo size).pair i j).natAbs ≤ 4 := by
  intro i j
  by_cases hij : i.val<j.val
  · have hc (u : Fin (aesExpandedWordCount size*32)) :
        Fin.castAdd (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) u =
        inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) u := rfl
    have ht (u : Fin (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size))) :
        Fin.natAdd (aesExpandedWordCount size*32) u = auxIndex _ _ u := rfl
    revert hij
    refine Fin.addCases ?_ ?_ i
    · intro u
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        simp only [hc]
        exact (aes_key_schedule_plain_merged_logical_pair_bound size u v huv).trans (by decide)
      · intro v _
        simp only [hc,ht]
        exact aes_key_schedule_plain_merged_mixed_pair_bound size u v
    · intro u
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        have hv := v.isLt
        change aesExpandedWordCount size*32+u.val<v.val at huv
        omega
      · intro v huv
        have huv' : u.val<v.val := by
          change aesExpandedWordCount size*32+u.val<aesExpandedWordCount size*32+v.val at huv
          omega
        simp only [ht]
        exact aes_key_schedule_plain_merged_auxiliary_pair_bound size u v huv'
  · have hz := terms_compile_pair_outside_upper
      (constraintFamilyTerms (aesKeySchedulePlainConstraints size)) i j hij
    change (aesKeySchedulePlainMergedQubo size).pair i j=0 at hz
    rw [hz]
    decide

def aesKeySchedulePlainTwiceSymmetricEntry (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size))) : Int :=
  if i=j then 2*(aesKeySchedulePlainMergedQubo size).linear i
  else if i.val<j.val then (aesKeySchedulePlainMergedQubo size).pair i j
  else (aesKeySchedulePlainMergedQubo size).pair j i

/-- Sharp symmetric maxQ4 for the actual merged ordinary-word subfamily. -/
theorem aes_key_schedule_plain_twice_symmetric_bound_attained (size : AesKeySize) :
    (∀ i j, (aesKeySchedulePlainTwiceSymmetricEntry size i j).natAbs≤8) ∧
    (∃ i, aesKeySchedulePlainTwiceSymmetricEntry size i i=8) := by
  have hd := aes_key_schedule_plain_merged_diagonal_bound_attained size
  have hp := aes_key_schedule_plain_merged_pair_bound size
  constructor
  · intro i j
    unfold aesKeySchedulePlainTwiceSymmetricEntry
    split
    · rw [Int.natAbs_mul]
      exact Nat.mul_le_mul_left 2 (hd.1 i)
    · split
      · exact (hp i j).trans (by decide)
      · exact (hp j i).trans (by decide)
  · obtain ⟨i,hi⟩ := hd.2
    refine ⟨i,?_⟩
    simp only [aesKeySchedulePlainTwiceSymmetricEntry,↓reduceIte,hi]
    rfl

end CryptoQUBO
