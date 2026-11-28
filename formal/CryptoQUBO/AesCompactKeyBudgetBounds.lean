module
public import CryptoQUBO.AesGenericNonlinearWordBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo

/-- Per-kind pair budgets, before merging shared monomials. -/
def towerBlockKindPairBudget {n : Nat} : TowerSourceBlock n → Nat
  | .gf4 _ => 18
  | .gf16 _ => 38
  | .xor _ => 32

theorem tower_block_kind_pair_bound {n : Nat} (b : TowerSourceBlock n)
    (hb : TowerBlockUniformPremises b) (i j : Fin n) (hij : i.val<j.val) :
    (towerBlockPairContribution b i j).natAbs≤towerBlockKindPairBudget b := by
  cases b with
  | gf4 w =>
    exact (reindexed_terms_coefficient_bounds currentGF4Terms w hb 17 18
      small_gf4_original_coefficient_bounds_attained.1
      (fun i j _ => small_gf4_original_coefficient_bounds_attained.2.1 i j)).2 i j hij
  | gf16 w =>
    exact (reindexed_terms_coefficient_bounds currentGF16Terms w hb 36 38
      small_current_gf16_original_coefficient_bounds_attained.1
      (fun i j _ => small_current_gf16_original_coefficient_bounds_attained.2.1 i j)).2 i j hij
  | xor row =>
    change (2*(affineWireCoefficient row i*affineWireCoefficient row j)).natAbs≤32
    simp only [Int.natAbs_mul]
    exact Nat.mul_le_mul_left 2 (Nat.mul_le_mul (hb.2 i) (hb.2 j))

theorem tower_program_kind_pair_bound {n : Nat} (bs : List (TowerSourceBlock n))
    (hb : ∀ b∈bs, TowerBlockUniformPremises b) (i j : Fin n) (hij : i.val<j.val) :
    ((termsCompile (towerSourceProgramTerms bs)).pair i j).natAbs≤
      (bs.map towerBlockKindPairBudget).sum := by
  rw [tower_program_pair_contributions _ i j hij]
  exact list_diagonal_budget_sum bs (fun b => towerBlockPairContribution b i j)
    towerBlockKindPairBudget (fun b hm => tower_block_kind_pair_bound b (hb b hm) i j hij)

/-- The two mathematical layouts each contain nine GF4, one GF16 and 25 XOR blocks. -/
theorem tower_selected_kind_pair_budget :
    (towerForward0Blocks.map towerBlockKindPairBudget).sum=1000 ∧
    (towerForward4Blocks.map towerBlockKindPairBudget).sum=1000 := by
  constructor <;> decide +kernel

theorem aes_structural_forward0_byte_pair_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward0Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound towerForward0Blocks tower_forward0_blocks_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.1] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

theorem aes_structural_forward4_byte_pair_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward4Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound towerForward4Blocks tower_forward4_blocks_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.2] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

/-- All masks: eight incident contributions add to the original diagonal budget. -/
theorem aes_byte_output_flip_budget_general (q : Quadratic (16+94)) (D P : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤D+8*P) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) q).pair i j).natAbs≤P) := by
  constructor
  · intro i
    have hp' (j : Fin 8) : (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs≤P := by
      unfold properCrossCoefficient
      split_ifs with h h
      · exact hp _ _ h
      · exact hp _ _ h
      · simp
    have hs := list_nat_uniform_sum_budget
      (List.ofFn (fun j : Fin 8 => (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs))
      P (by intro x hx; obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hx; exact hp' j)
    simp only [List.length_ofFn] at hs
    have h := byte_output_flip_diagonal_budget 94 c q i
    have hb := hd i
    omega
  · intro i j hij
    rw [flip_input_pair_magnitude _ _ _ _ _ _ hij]
    exact hp i j hij

theorem aes_structural_forward0_mask_10520_1000 (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward0Polynomial).linear i).natAbs≤10520) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward0Polynomial).pair i j).natAbs≤1000) :=
  aes_byte_output_flip_budget_general _ 2520 1000 aes_structural_forward0_byte_coefficient_bounds.1
    aes_structural_forward0_byte_pair_1000 c

theorem aes_structural_forward4_mask_10520_1000 (c : Assignment 8) :
    (∀ i, ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward4Polynomial).linear i).natAbs≤10520) ∧
    (∀ i j, i.val<j.val → ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      aesStructuralForward4Polynomial).pair i j).natAbs≤1000) :=
  aes_byte_output_flip_budget_general _ 2520 1000 aes_structural_forward4_byte_coefficient_bounds.1
    aes_structural_forward4_byte_pair_1000 c
end CryptoQUBO
