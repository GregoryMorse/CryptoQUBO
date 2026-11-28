module
public import CryptoQUBO.AesGenericReverseKeyProofs
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesKeyWordCoreQubo aesKeyWordFlatQubo

/-- Concrete selected-generator diagonal bound, composed from the already
checked nonlinear words, shared word write, and all-branch transport. -/
theorem aes_structural_selected_generated_word_diagonal_composed (size : AesKeySize) (k : Nat) :
    ∀ i, ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.linear i).natAbs≤14001 := by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
    ∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001
  have h4 : R aesStructuralForward4Polynomial := by
    intro c
    exact (aes_key_word_flat_component_coefficient_bounds _
      (aes_structural_forward4_rot_rcon_coefficient_bounds_generic c).1
      (aes_structural_forward4_rot_rcon_coefficient_bounds_generic c).2).1
  have h0 : R aesStructuralForward0Polynomial := by
    intro c
    exact (aes_key_word_flat_component_coefficient_bounds _
      (aes_structural_forward0_rot_rcon_coefficient_bounds_generic c).1
      (aes_structural_forward0_rot_rcon_coefficient_bounds_generic c).2).1
  have hs0 : ∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94)
      aesStructuralForward0Polynomial)).linear i).natAbs≤14001 :=
    (aes_key_word_flat_component_coefficient_bounds _
      (fun i => (aes_structural_forward0_sub_word_coefficient_bounds_generic.1 i).trans (by decide))
      aes_structural_forward0_sub_word_coefficient_bounds_generic.2).1
  cases size with
  | aes128 =>
    exact aes_key_generated_diagonal_only (a:=94) aesStructuralForward4Polynomial .aes128 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes192 =>
    exact aes_key_generated_diagonal_only (a:=94) aesStructuralForward4Polynomial .aes192 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes256 =>
    exact aes_key_generated_diagonal_only (a:=94) aesStructuralForward0Polynomial .aes256 h0
      (fun _ => hs0) k

/-- Preserve the entire generated-word contract, including the independently
checked1330 pair field, while using the concrete composed diagonal proof. -/
theorem aes_structural_selected_generated_word_composed_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  ⟨aes_structural_selected_generated_word_diagonal_composed size k,
    aes_structural_selected_generated_word_pair_generic size k⟩

/-- Shared diagonals receive14001 from the previous-word owner and1 from each
of the base/output roles; private diagonals retain their single-owner bound. -/
theorem aes_structural_selected_key_family_diagonal_composed (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_diagonal_composed size))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_diagonal_composed size) i).trans (by decide))

end CryptoQUBO
