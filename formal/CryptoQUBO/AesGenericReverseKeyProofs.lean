module
public import CryptoQUBO.AesSparseRowKeyProofs
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile

/-- Wire reversal preserves a pair bound for an arbitrary polynomial; no
closed byte polynomial is normalized to prove this conversion. -/
theorem aes_lsb_to_msb_pair_bound_generic {a : Nat} (q : Quadratic (16+a)) (P : Nat)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    ∀ i j, i.val<j.val → ((aesLsbToMsbQubo q).pair i j).natAbs≤P :=
  reindexed_quadratic_pair_bound (aesByteFullReverse a)
    (aes_byte_full_reverse_injective a) q P hp

/-- First sum the actual shared block contributions, then reverse wire order. -/
theorem tower_program_reversed_kind_pair_bound {a : Nat} (bs : List (TowerSourceBlock (16+a)))
    (hb : ∀ b∈bs, TowerBlockUniformPremises b) :
    ∀ i j, i.val<j.val → ((aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms bs))).pair i j).natAbs≤
      (bs.map towerBlockKindPairBudget).sum :=
  aes_lsb_to_msb_pair_bound_generic _ _ (tower_program_kind_pair_bound_only bs hb)

theorem aes_structural_forward0_byte_pair_generic_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward0Polynomial.pair i j).natAbs≤1000 := by
  have h := tower_program_reversed_kind_pair_bound (a:=94) towerForward0Blocks
    tower_forward0_blocks_sparse_uniform_premises
  simpa only [tower_selected_kind_pair_budget.1,aesStructuralForward0Polynomial] using h

theorem aes_structural_forward4_byte_pair_generic_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward4Polynomial.pair i j).natAbs≤1000 := by
  have h := tower_program_reversed_kind_pair_bound (a:=94) towerForward4Blocks
    tower_forward4_blocks_sparse_uniform_premises
  simpa only [tower_selected_kind_pair_budget.2,aesStructuralForward4Polynomial] using h

theorem aes_structural_selected_byte_pair_generic (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedKeyPolynomial size).pair i j).natAbs≤1000 := by
  cases size with
  | aes128 => exact aes_structural_forward4_byte_pair_generic_1000
  | aes192 => exact aes_structural_forward4_byte_pair_generic_1000
  | aes256 => exact aes_structural_forward0_byte_pair_generic_1000

theorem aes_structural_selected_generated_word_pair_generic (size : AesKeySize) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.pair i j).natAbs≤1330  :=
  aes_key_generated_pair_from_byte_pure (aesStructuralSelectedKeyPolynomial size) size
    (aes_structural_selected_byte_pair_generic size) k

theorem aes_structural_selected_generated_word_generic_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  ⟨aes_structural_selected_generated_word_diagonal_only size k,aes_structural_selected_generated_word_pair_generic size k⟩

theorem aes_structural_selected_key_family_pair_bounds_generic (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_generic size)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_generic size)

end CryptoQUBO
