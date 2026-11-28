module
public import CryptoQUBO.AesCompactKeyBudgetBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesKeyWordCoreQubo aesKeyWordFlatQubo

theorem reindexed_quadratic_linear_budget {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic k) (D : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D) (i : Fin n) :
    ((termsCompile (reindexTerms w (quadraticTermList q))).linear i).natAbs≤D := by
  by_cases hi : ∃ u, w u=i
  · obtain ⟨u,rfl⟩ := hi
    rw [reindexed_quadratic_linear_at _ hw]
    exact hd u
  · rw [reindexed_quadratic_linear_outside _ _ _ hi]
    exact Nat.zero_le _

/-- Contributions on shared wires add; slack makes exact cancellation unnecessary here. -/
theorem aes_key_word_flat_additive_bounds {a : Nat} (q : Quadratic (64+a)) (D P : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    (∀ i, ((aesKeyWordFlatQubo q).linear i).natAbs≤D+4) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo q).pair i j).natAbs≤P+4) := by
  have he := quadratic_eval_coefficient_transport _ _ (aes_key_word_core_full_reindex_eval a q)
  constructor
  · apply aes_key_word_flat_diagonal_bound a (D+4) q
    intro i
    rw [he.2.1 i,terms_compile_linear_append]
    exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
      (reindexed_quadratic_linear_budget _ (aes_key_word_byte_full_wires_injective a) q D hd i)
      (reindexed_quadratic_linear_budget _ (aes_key_word_xor_full_wires_injective a)
        aesWordXorQubo 4 aes_word_xor_coefficient_bounds_attained.1 i))
  · apply aes_key_word_flat_pair_bound a (P+4) q
    intro i j hij
    rw [he.2.2 i j hij,terms_compile_pair_append]
    exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
      (reindexed_quadratic_pair_bound _ (aes_key_word_byte_full_wires_injective a) q P hp i j hij)
      (reindexed_quadratic_pair_bound _ (aes_key_word_xor_full_wires_injective a)
        aesWordXorQubo 4 (fun u v _ => aes_word_xor_coefficient_bounds_attained.2.1 u v) i j hij))

theorem aes_structural_forward0_rot_rcon_compact_word_bounds (c : Assignment 32) :
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c)).pair i j).natAbs≤1330) := by
  have hb := aes_rot_rcon_word_coefficient_bounds_generic aesStructuralForward0Polynomial 10520 1000
    aes_structural_forward0_mask_10520_1000 c
  have h := aes_key_word_flat_additive_bounds _ 10520 1000 hb.1 hb.2
  exact ⟨fun i => (h.1 i).trans (by decide),fun i j hij => (h.2 i j hij).trans (by decide)⟩

theorem aes_structural_forward4_rot_rcon_compact_word_bounds (c : Assignment 32) :
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c)).pair i j).natAbs≤1330) := by
  have hb := aes_rot_rcon_word_coefficient_bounds_generic aesStructuralForward4Polynomial 10520 1000
    aes_structural_forward4_mask_10520_1000 c
  have h := aes_key_word_flat_additive_bounds _ 10520 1000 hb.1 hb.2
  exact ⟨fun i => (h.1 i).trans (by decide),fun i j hij => (h.2 i j hij).trans (by decide)⟩

theorem aes_structural_forward0_sub_compact_word_bounds :
    (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial)).pair i j).natAbs≤1330) := by
  have hb := aes_sub_word_coefficient_bounds_generic aesStructuralForward0Polynomial 2520 1000
    ⟨aes_structural_forward0_byte_coefficient_bounds.1,aes_structural_forward0_byte_pair_1000⟩
  have h := aes_key_word_flat_additive_bounds _ 2520 1000 hb.1 hb.2
  exact ⟨fun i => (h.1 i).trans (by decide),fun i j hij => (h.2 i j hij).trans (by decide)⟩

/-- All source algorithm branches and all three sizes, including AES256 extra SubWord. -/
theorem aes_structural_selected_generated_word_compact_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
  have h4 : R aesStructuralForward4Polynomial := aes_structural_forward4_rot_rcon_compact_word_bounds
  cases size with
  | aes128 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward4Polynomial .aes128 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes192 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward4Polynomial .aes192 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes256 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) aesStructuralForward0Polynomial .aes256
      aes_structural_forward0_rot_rcon_compact_word_bounds
      (fun _ => aes_structural_forward0_sub_compact_word_bounds) k

theorem aes_structural_selected_key_family_diagonal_bound_compact (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_compact_bounds size k).1))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_compact_bounds size k).1) i).trans (by decide))

theorem aes_structural_selected_key_family_pair_bounds_compact (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_compact_bounds size k).2)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_compact_bounds size k).2)
end CryptoQUBO
