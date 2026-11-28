module
public import CryptoQUBO.AesStructuralKeyGeneratorBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 200000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo

/-- Every small mathematical block contributes once; shared coefficients add. -/
theorem tower_program_uniform_coefficient_bounds {n : Nat}
    (bs : List (TowerSourceBlock n)) (hb : ∀ b∈bs, TowerBlockUniformPremises b) :
    (∀ i, ((termsCompile (towerSourceProgramTerms bs)).linear i).natAbs≤bs.length*72) ∧
    (∀ i j, i.val<j.val → ((termsCompile (towerSourceProgramTerms bs)).pair i j).natAbs≤bs.length*38) := by
  have hs (D : Nat) : (bs.map (fun _ => D)).sum=bs.length*D := by
    clear hb
    induction bs with
    | nil => simp only [List.map_nil,List.sum_nil,List.length_nil,Nat.zero_mul]
    | cons b bs ih => simp only [List.map_cons,List.sum_cons,List.length_cons,ih,Nat.succ_mul]; omega
  constructor
  · intro i
    rw [tower_program_linear_contributions]
    have h := list_diagonal_budget_sum bs (fun b => towerBlockLinearContribution b i)
      (fun _ => 72) (fun b hmem => (tower_block_uniform_coefficient_bounds b (hb b hmem)).1 i)
    rw [hs] at h
    exact h
  · intro i j hij
    rw [tower_program_pair_contributions _ i j hij]
    have h := list_diagonal_budget_sum bs (fun b => towerBlockPairContribution b i j)
      (fun _ => 38) (fun b hmem => (tower_block_uniform_coefficient_bounds b (hb b hmem)).2 i j hij)
    rw [hs] at h
    exact h

/-- Premises of the generic budget, checked on the 35 explicitly defined basis4 blocks. -/
theorem tower_forward4_blocks_uniform_premises :
    ∀ b∈towerForward4Blocks, TowerBlockUniformPremises b := by
  simp only [towerForward4Blocks,List.forall_mem_cons,TowerBlockUniformPremises,Function.Injective]
  repeat' first
    | apply And.intro
    | exact List.forall_mem_nil _
    | decide +kernel

theorem aes_structural_forward4_block_coefficient_bounds :
    (∀ i : Fin 110, ((termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → ((termsCompile (towerSourceProgramTerms towerForward4Blocks)).pair i j).natAbs≤1330) := by
  have h := tower_program_uniform_coefficient_bounds towerForward4Blocks tower_forward4_blocks_uniform_premises
  have hl : towerForward4Blocks.length=35 := by decide +kernel
  simpa only [hl,Nat.reduceMul] using h

theorem aes_structural_forward4_byte_coefficient_bounds :
    (∀ i : Fin 110, (aesStructuralForward4Polynomial.linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → (aesStructuralForward4Polynomial.pair i j).natAbs≤1330) := by
  let R (q : Quadratic 110) : Prop :=
    (∀ i, (q.linear i).natAbs≤2520) ∧ (∀ i j, i.val<j.val → (q.pair i j).natAbs≤1330)
  have hb : R (aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks))) := by
    constructor
    · intro i
      exact (congrArg Int.natAbs (aes_lsb_to_msb_linear_reversed 94
        (termsCompile (towerSourceProgramTerms towerForward4Blocks)) i)).trans_le
        (aes_structural_forward4_block_coefficient_bounds.1 _)
    · exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
        (aes_byte_full_reverse_injective 94) _ 1330 aes_structural_forward4_block_coefficient_bounds.2
  have he : aesStructuralForward4Polynomial=
      aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks)) := rfl
  exact (congrArg R he).mpr hb

theorem aes_structural_forward4_output_flip_bounds (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward4Polynomial).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward4Polynomial).pair i j).natAbs≤1330) :=
  aes_byte_output_flip_budget_2520_1330 aesStructuralForward4Polynomial
    aes_structural_forward4_byte_coefficient_bounds.1 aes_structural_forward4_byte_coefficient_bounds.2 c

theorem aes_structural_forward4_rot_rcon_coefficient_bounds (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c).pair i j).natAbs≤1330) := by
  constructor
  · intro i
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    exact (aes_structural_forward4_output_flip_bounds _).1 u
  · intro i j hij
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 j
    by_cases hst : s=t
    · subst t
      have he := aes_rot_rcon_pair_at_byte aesStructuralForward4Polynomial c s u v hij
      rw [aes_rot_rcon_local_flags_as_output_mask] at he
      apply (congrArg Int.natAbs he).trans_le
      unfold quadraticCrossCoefficient
      split_ifs with huv
      · exact (aes_structural_forward4_output_flip_bounds _).2 u v huv
      · have hne : u≠v := by intro h; subst v; omega
        have hn : u.val≠v.val := fun h => hne (Fin.ext h)
        exact (aes_structural_forward4_output_flip_bounds _).2 v u (by omega)
    · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
      simp

theorem aes_structural_forward4_rot_rcon_key_word_bounds (c : Assignment 32) :
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c)).pair i j).natAbs≤1330) :=
  aes_key_word_flat_component_coefficient_bounds _
    (aes_structural_forward4_rot_rcon_coefficient_bounds c).1 (aes_structural_forward4_rot_rcon_coefficient_bounds c).2

/-- Selected generator directly: basis4 blocks for128/192; basis0 blocks for256. -/
theorem aes_structural_selected_generated_word_uniform_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
  have h4 : R aesStructuralForward4Polynomial := aes_structural_forward4_rot_rcon_key_word_bounds
  cases size with
  | aes128 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward4Polynomial .aes128 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes192 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward4Polynomial .aes192 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes256 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward0Polynomial .aes256
      aes_structural_forward0_rot_rcon_key_word_bounds
      (fun _ => aes_structural_forward0_sub_key_word_bounds) k

theorem aes_structural_selected_key_family_diagonal_bound_uniform (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_uniform_bounds size k).1))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_uniform_bounds size k).1) i).trans (by decide))

theorem aes_structural_selected_key_family_pair_bounds_uniform (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_uniform_bounds size k).2)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_uniform_bounds size k).2)

end CryptoQUBO
