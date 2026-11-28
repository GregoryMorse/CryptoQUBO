module
public import CryptoQUBO.AesSelectedKeyPolynomialBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 200000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo

/-- Bounds are on the mathematical block generator itself, without source-list transport. -/
theorem aes_structural_forward0_block_coefficient_bounds :
    (∀ i : Fin 110, ((termsCompile (towerSourceProgramTerms towerForward0Blocks)).linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → ((termsCompile (towerSourceProgramTerms towerForward0Blocks)).pair i j).natAbs≤1330) := by
  constructor
  · intro i
    rw [tower_program_linear_contributions]
    have h := list_diagonal_budget_sum towerForward0Blocks (fun b => towerBlockLinearContribution b i)
      (fun _ => 72) (fun b hb => (tower_block_uniform_coefficient_bounds b
        (tower_forward0_blocks_uniform_premises b hb)).1 i)
    have hs : (towerForward0Blocks.map (fun _ => (72 : Nat))).sum=2520 := by decide +kernel
    rw [hs] at h
    exact h
  · intro i j hij
    rw [tower_program_pair_contributions _ i j hij]
    have h := list_diagonal_budget_sum towerForward0Blocks (fun b => towerBlockPairContribution b i j)
      (fun _ => 38) (fun b hb => (tower_block_uniform_coefficient_bounds b
        (tower_forward0_blocks_uniform_premises b hb)).2 i j hij)
    have hs : (towerForward0Blocks.map (fun _ => (38 : Nat))).sum=1330 := by decide +kernel
    rw [hs] at h
    exact h

theorem aes_structural_forward0_byte_coefficient_bounds :
    (∀ i : Fin 110, (aesStructuralForward0Polynomial.linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → (aesStructuralForward0Polynomial.pair i j).natAbs≤1330) := by
  let R (q : Quadratic 110) : Prop :=
    (∀ i, (q.linear i).natAbs≤2520) ∧ (∀ i j, i.val<j.val → (q.pair i j).natAbs≤1330)
  have hb : R (aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward0Blocks))) := by
    constructor
    · intro i
      exact (congrArg Int.natAbs (aes_lsb_to_msb_linear_reversed 94
        (termsCompile (towerSourceProgramTerms towerForward0Blocks)) i)).trans_le
        (aes_structural_forward0_block_coefficient_bounds.1 _)
    · exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
        (aes_byte_full_reverse_injective 94) _ 1330 aes_structural_forward0_block_coefficient_bounds.2
  have he : aesStructuralForward0Polynomial=
      aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward0Blocks)) := rfl
  exact (congrArg R he).mpr hb

/-- All output masks: base diagonal plus the eight actual incident pair budgets. -/
theorem aes_byte_output_flip_budget_2520_1330 (q : Quadratic (16+94))
    (hd : ∀ i, (q.linear i).natAbs≤2520)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤1330) (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) q).pair i j).natAbs≤1330) := by
  constructor
  · intro i
    have hp' (j : Fin 8) : (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs≤1330 := by
      unfold properCrossCoefficient
      split_ifs with h h
      · exact hp _ _ h
      · exact hp _ _ h
      · simp
    have hs := list_nat_uniform_sum_budget
      (List.ofFn (fun j : Fin 8 => (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs))
      1330 (by intro x hx; obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hx; exact hp' j)
    simp only [List.length_ofFn] at hs
    have h := byte_output_flip_diagonal_budget 94 c q i
    have hb := hd i
    omega
  · intro i j hij
    rw [flip_input_pair_magnitude _ _ _ _ _ _ hij]
    exact hp i j hij

theorem aes_structural_forward0_output_flip_bounds (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward0Polynomial).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward0Polynomial).pair i j).natAbs≤1330) :=
  aes_byte_output_flip_budget_2520_1330 aesStructuralForward0Polynomial
    aes_structural_forward0_byte_coefficient_bounds.1 aes_structural_forward0_byte_coefficient_bounds.2 c

theorem aes_structural_forward0_sub_word_coefficient_bounds :
    (∀ i, ((aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial).linear i).natAbs≤2520) ∧
    (∀ i j, i.val<j.val → ((aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial).pair i j).natAbs≤1330) := by
  constructor
  · exact qubo_disjoint_block_linear_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective 94)
      (fun _ => aesStructuralForward0Polynomial) 2520 (fun _ => aes_structural_forward0_byte_coefficient_bounds.1)
  · exact qubo_disjoint_block_pair_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective 94)
      (fun _ => aesStructuralForward0Polynomial) 1330 (fun _ => aes_structural_forward0_byte_coefficient_bounds.2)

theorem aes_structural_forward0_rot_rcon_coefficient_bounds (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c).pair i j).natAbs≤1330) := by
  constructor
  · intro i
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    exact (aes_structural_forward0_output_flip_bounds _).1 u
  · intro i j hij
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 j
    by_cases hst : s=t
    · subst t
      have he := aes_rot_rcon_pair_at_byte aesStructuralForward0Polynomial c s u v hij
      rw [aes_rot_rcon_local_flags_as_output_mask] at he
      apply (congrArg Int.natAbs he).trans_le
      unfold quadraticCrossCoefficient
      split_ifs with huv
      · exact (aes_structural_forward0_output_flip_bounds _).2 u v huv
      · have hne : u≠v := by intro h; subst v; omega
        have hn : u.val≠v.val := fun h => hne (Fin.ext h)
        exact (aes_structural_forward0_output_flip_bounds _).2 v u (by omega)
    · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
      simp

theorem aes_structural_forward0_rot_rcon_key_word_bounds (c : Assignment 32) :
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c)).pair i j).natAbs≤1330) :=
  aes_key_word_flat_component_coefficient_bounds _
    (aes_structural_forward0_rot_rcon_coefficient_bounds c).1 (aes_structural_forward0_rot_rcon_coefficient_bounds c).2

theorem aes_structural_forward0_sub_key_word_bounds :
    (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial)).pair i j).natAbs≤1330) :=
  aes_key_word_flat_component_coefficient_bounds _
    (fun i => (aes_structural_forward0_sub_word_coefficient_bounds.1 i).trans (by decide))
    aes_structural_forward0_sub_word_coefficient_bounds.2

/-- Selected generator directly: basis4 blocks for128/192; basis0 blocks for256. -/
theorem aes_structural_selected_generated_word_generator_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
  have hraw : R (aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks))) := by
    intro c
    exact ⟨fun i => (tower_forward4_msb_key_word_flat_diagonal_bound c i).trans (by decide),
      fun i j hij => (tower_forward4_msb_key_word_flat_pair_bound c i j hij).trans (by decide)⟩
  have he : aesStructuralForward4Polynomial=
      aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks)) := rfl
  have h4 : R aesStructuralForward4Polynomial := (congrArg R he).mpr hraw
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

theorem aes_structural_selected_key_family_diagonal_bound_generator (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_generator_bounds size k).1))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_generator_bounds size k).1) i).trans (by decide))

theorem aes_structural_selected_key_family_pair_bounds_generator (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_generator_bounds size k).2)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_generator_bounds size k).2)

end CryptoQUBO
