module
public import CryptoQUBO.AesKeyScheduleCoefficientIncidence
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

theorem constraint_family_constant_cons {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) :
    (constraintFamilyQubo (c::cs)).constant =
      c.qubo.constant + (constraintFamilyQubo cs).constant := by
  have h := constraint_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_zero_join,coefficient_zero_join,coefficient_zero_join,
    coefficient_zero_join,quadratic_coefficient_zero_eval,
    quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval] at h
  exact h

/-- The actual family compiler adds all contributions to a shared logical diagonal. -/
theorem constraint_family_logical_linear_cons {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (v : Fin n) :
    (constraintFamilyQubo (c::cs)).linear
        (inputIndex n (constraintFamilyAuxiliaryCount (c::cs)) v) =
      c.qubo.linear (inputIndex n c.auxiliaryCount v) +
        (constraintFamilyQubo cs).linear (inputIndex n (constraintFamilyAuxiliaryCount cs) v) := by
  have h := constraint_family_qubo_join c cs (coefficientOneAssignment v)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (constraintFamilyAuxiliaryCount cs))
  rw [coefficient_zero_join,coefficient_one_join_input,coefficient_one_join_input,
    coefficient_one_join_input,quadratic_coefficient_one_eval,
    quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    constraint_family_constant_cons] at h
  omega

theorem constraint_family_logical_linear_sum {n : Nat}
    (cs : List (CompiledConstraint n)) (v : Fin n) :
    (constraintFamilyQubo cs).linear (inputIndex n (constraintFamilyAuxiliaryCount cs) v) =
      (cs.map (fun c => c.qubo.linear (inputIndex n c.auxiliaryCount v))).sum := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    rw [constraint_family_logical_linear_cons,ih]
    rfl

def aesKeySchedulePlainConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesExpandedWordCount size*32)) :=
  (aesKeySchedulePlainEntries size).map (fun entry =>
    pullbackCompiledConstraint (aesKeyScheduleWordWires size entry) aesKeyPlainWordConstraint)

def aesKeySchedulePlainMergedQubo (size : AesKeySize) :
    Quadratic (aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) :=
  constraintFamilyQubo (aesKeySchedulePlainConstraints size)

/-- This is the exact ordinary-word subfamily of the existing key-schedule compiler. -/
theorem aes_key_schedule_plain_constraints_exact {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) (size : AesKeySize) :
    (aesKeySchedulePlainEntries size).map (aesKeyScheduleWordConstraint q he size) =
      aesKeySchedulePlainConstraints size := by
  unfold aesKeySchedulePlainConstraints
  apply List.map_congr_left
  intro entry he
  exact aes_key_schedule_plain_word_constraint_exact q _ size entry he

theorem aes_key_schedule_plain_merged_logical_diagonal (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    (aesKeySchedulePlainMergedQubo size).linear
        (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) v) =
      aesKeySchedulePlainLogicalDiagonalSum size v := by
  rw [aesKeySchedulePlainMergedQubo,constraint_family_logical_linear_sum]
  simp only [aesKeySchedulePlainConstraints,aesKeySchedulePlainLogicalDiagonalSum,List.map_map,
    Function.comp_def,pullbackCompiledConstraint,aesKeyPlainWordConstraint,aesKeySchedulePlainWordQubo]

/-- An actual compiled-polynomial bound, including a wire where three entries add. -/
theorem aes_key_schedule_plain_merged_logical_bound_attained (size : AesKeySize) :
    (∀ v : Fin (aesExpandedWordCount size*32),
      0 ≤ (aesKeySchedulePlainMergedQubo size).linear
          (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) v) ∧
      (aesKeySchedulePlainMergedQubo size).linear
          (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size)) v) ≤ 3) ∧
    (aesKeySchedulePlainMergedQubo size).linear
      (inputIndex _ (constraintFamilyAuxiliaryCount (aesKeySchedulePlainConstraints size))
        ⟨32*(aesKeyWords size+1),by cases size <;> decide⟩) = 3 := by
  constructor
  · intro v
    rw [aes_key_schedule_plain_merged_logical_diagonal]
    exact aes_key_schedule_plain_logical_diagonal_sum_bound size v
  · rw [aes_key_schedule_plain_merged_logical_diagonal]
    exact aes_key_schedule_plain_logical_diagonal_sum_attained size

end CryptoQUBO
