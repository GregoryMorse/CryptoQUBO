module
public import CryptoQUBO.AesKeyPolynomialOwnership
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 200000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile towerForward0Qubo flipInputQubo

theorem aes_key_generated_all_branch_polynomial_bounds {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hrot : ∀ c, (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330))
    (hsub : 6<aesKeyWords size → (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo q)).linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo q)).pair i j).natAbs≤1330))
    (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData q size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let P (c : PolynomialConstraint 96) : Prop :=
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330)
  change P (aesKeyGeneratedWordPolynomialData q size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordPolynomialData q size k=
        ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (k/aesKeyWords size))⟩ := by
      unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
      exact ite_eq_left h0
    exact (congrArg P hc).mpr (hrot _)
  · by_cases hs : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordPolynomialData q size k=
          ⟨32+(a*4+32),aesSubWordWriteQubo q⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_left hs]
      exact (congrArg P hc).mpr (hsub hs.1)
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32,aesWordXorQubo⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_right hs]
      apply (congrArg P hc).mpr
      constructor
      · intro i; exact aes_word_xor_coefficient_bounds_attained.1 i |>.trans (by decide)
      · intro i j _; exact aes_word_xor_coefficient_bounds_attained.2.1 i j |>.trans (by decide)

/-- Numerical premises are discharged on the actual selected polynomials.
AES128/192 use basis4 with arbitrary Rcon; AES256 uses basis0 including SubWord. -/
theorem aes_selected_generated_word_polynomial_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
      (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
  have hraw : R (aesLsbToMsbQubo (a:=94) towerForward4Qubo) := by
    intro c
    have h := (tower_forward4_accepted_msb_key_word_flat_twice_symmetric_maximum c).1
    constructor
    · intro i
      exact (quadratic_diagonal_bound_of_twice_symmetric_bound _ 49 h i).trans (by decide)
    · intro i j hij
      exact (quadratic_upper_pair_bound_of_twice_symmetric_bound _ 98 h i j hij).trans (by decide)
  have he : towerForward4MsbQubo=aesLsbToMsbQubo (a:=94) towerForward4Qubo := rfl
  have h4 : R towerForward4MsbQubo := (congrArg R he).mpr hraw
  cases size with
  | aes128 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) towerForward4MsbQubo .aes128 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes192 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) towerForward4MsbQubo .aes192 h4
      (fun h => by simp [aesKeyWords] at h) k
  | aes256 =>
    exact aes_key_generated_all_branch_polynomial_bounds (a:=94) towerForward0MsbQubo .aes256
      tower_forward0_msb_rot_rcon_key_word_bounds
      (fun _ => tower_forward0_msb_sub_key_word_bounds) k

/-- Generic transport keeps closed byte-polynomial definitions opaque. -/
theorem aes_generated_word_polynomial_bounds_transport {a : Nat}
    (p q : Quadratic (16+a)) (h : p=q) (size : AesKeySize) (k : Nat)
    (hb : let c := aesKeyGeneratedWordPolynomialData q size k
      (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330)) :
    let c := aesKeyGeneratedWordPolynomialData p size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  subst q
  exact hb

theorem aes_structural_selected_generated_word_polynomial_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  aes_generated_word_polynomial_bounds_transport (a:=94) _ _
    (aes_structural_selected_key_polynomial_source size) size k
    (aes_selected_generated_word_polynomial_bounds size k)

/-- Direct proof of the full existing key-family diagonal contract. -/
theorem aes_structural_selected_key_family_diagonal_bound_direct (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_polynomial_bounds size k).1))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_polynomial_bounds size k).1) i).trans (by decide))

/-- Direct proof of the full existing logical-pair and every-member contract. -/
theorem aes_structural_selected_key_family_pair_bounds_direct (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_polynomial_bounds size k).2)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (fun k => (aes_structural_selected_generated_word_polynomial_bounds size k).2)

end CryptoQUBO
