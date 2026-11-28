module
public import CryptoQUBO.AesPairOnlyKeyProofs
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO

/-- A sparse row has bounded scalar coefficients; each nonzero wire occurs
at most once. Constants do not contribute to wire coefficients. -/
def AffineSparseWireBound {n : Nat} (B : Nat) : Affine n → Prop
  | [] => True
  | .constant _ :: row => AffineSparseWireBound B row
  | .linear v j :: row => v.natAbs≤B ∧
      row.all (fun t => decide (linearWireCoefficient j t=0))=true ∧
      AffineSparseWireBound B row

theorem affine_wire_zero_of_termwise_zero {n : Nat} (row : Affine n) (i : Fin n)
    (hz : ∀ t∈row, linearWireCoefficient i t=0) : affineWireCoefficient row i=0 := by
  induction row with
  | nil => rfl
  | cons t row ih =>
    change linearWireCoefficient i t+affineWireCoefficient row i=0
    rw [hz t (by simp),ih (fun u hu => hz u (by simp [hu]))]
    rfl

/-- Structural bound valid for every wire, without enumerating the wire domain. -/
theorem affine_sparse_wire_bound {n : Nat} (row : Affine n) (B : Nat)
    (hb : AffineSparseWireBound B row) : ∀ i, (affineWireCoefficient row i).natAbs≤B := by
  induction row with
  | nil => intro i; exact Nat.zero_le B
  | cons t row ih =>
    cases t with
    | constant c =>
      intro i
      change (0+affineWireCoefficient row i).natAbs≤B
      simpa only [Int.zero_add] using ih hb i
    | linear v j =>
      rcases hb with ⟨hv,hz,hr⟩
      intro i
      change ((if j=i then v else 0)+affineWireCoefficient row i).natAbs≤B
      by_cases hji : j=i
      · subst i
        have hzero : affineWireCoefficient row j=0 :=
          affine_wire_zero_of_termwise_zero row j (fun t ht =>
            of_decide_eq_true (List.all_eq_true.mp hz t ht))
        simpa only [ite_true,Int.add_zero,hzero] using hv
      · simpa only [hji,ite_false,Int.zero_add] using ih hr i

/-- The 35 mathematical basis0 blocks satisfy the original premises via sparse rows. -/
theorem tower_forward0_blocks_sparse_uniform_premises :
    ∀ b∈towerForward0Blocks, TowerBlockUniformPremises b := by
  simp only [towerForward0Blocks,List.forall_mem_cons,TowerBlockUniformPremises,Function.Injective]
  repeat' first
    | exact affine_sparse_wire_bound _ _ (by
        simp only [AffineSparseWireBound]
        decide +kernel)
    | apply And.intro
    | exact List.forall_mem_nil _
    | decide +kernel

/-- The same argument covers the distinct basis4 layout and retains every offset. -/
theorem tower_forward4_blocks_sparse_uniform_premises :
    ∀ b∈towerForward4Blocks, TowerBlockUniformPremises b := by
  simp only [towerForward4Blocks,List.forall_mem_cons,TowerBlockUniformPremises,Function.Injective]
  repeat' first
    | exact affine_sparse_wire_bound _ _ (by
        simp only [AffineSparseWireBound]
        decide +kernel)
    | apply And.intro
    | exact List.forall_mem_nil _
    | decide +kernel

attribute [local irreducible] termsCompile flipInputQubo aesKeyWordCoreQubo aesKeyWordFlatQubo

theorem aes_structural_forward0_byte_pair_sparse_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward0Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound_only towerForward0Blocks tower_forward0_blocks_sparse_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.1] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

theorem aes_structural_forward4_byte_pair_sparse_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward4Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound_only towerForward4Blocks tower_forward4_blocks_sparse_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.2] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

theorem aes_structural_selected_byte_pair_sparse (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedKeyPolynomial size).pair i j).natAbs≤1000 := by
  cases size with
  | aes128 => exact aes_structural_forward4_byte_pair_sparse_1000
  | aes192 => exact aes_structural_forward4_byte_pair_sparse_1000
  | aes256 => exact aes_structural_forward0_byte_pair_sparse_1000

theorem aes_structural_selected_generated_word_pair_sparse (size : AesKeySize) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.pair i j).natAbs≤1330  :=
  aes_key_generated_pair_from_byte_pure (aesStructuralSelectedKeyPolynomial size) size
    (aes_structural_selected_byte_pair_sparse size) k

theorem aes_structural_selected_generated_word_sparse_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  ⟨aes_structural_selected_generated_word_diagonal_only size k,aes_structural_selected_generated_word_pair_sparse size k⟩

theorem aes_structural_selected_key_family_pair_bounds_sparse (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_sparse size)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_sparse size)

end CryptoQUBO
