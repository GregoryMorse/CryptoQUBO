module
public import CryptoQUBO.AesStructuralCipherAttainment
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- Reuse an accepted coefficient bound after erasing semantic fields. -/
theorem polynomial_family_data_diagonal_bound {n : Nat}
    (cs : List (CompiledConstraint n)) (b : Nat)
    (h : ∀ i, ((constraintFamilyQubo cs).linear i).natAbs≤b) :
    ∀ i, ((polynomialFamilyQubo (cs.map CompiledConstraint.polynomialData)).linear i).natAbs≤b := by
  let P (p : (a : Nat) × List (QTerm (n+a))) : Prop :=
    ∀ i, ((termsCompile p.2).linear i).natAbs≤b
  have he := congrArg P (polynomial_family_data_packet cs)
  exact he.mpr h

/-- Injective primary pullback preserves the family logical budget, and gives
zero outside the image; shared coefficients are still their full signed sums. -/
theorem polynomial_family_pullback_logical_diagonal_bound {n k : Nat}
    (w : Fin k → Fin n) (hw : Function.Injective w)
    (cs : List (PolynomialConstraint k)) (b : Nat)
    (hb : ∀ i, ((polynomialFamilyQubo cs).linear i).natAbs≤b) (v : Fin n) :
    ((polynomialFamilyQubo (cs.map (polynomialConstraintPullback w))).linear
      (inputIndex n _ v)).natAbs≤b := by
  rw [polynomial_family_logical_linear_sum]
  simp only [List.map_map,Function.comp_def]
  by_cases hv : ∃ u, w u=v
  · obtain ⟨u,rfl⟩ := hv
    have he : (cs.map (fun c =>
        (polynomialConstraintPullback w c).qubo.linear
          (inputIndex n (polynomialConstraintPullback w c).auxiliaryCount (w u)))).sum=
        (cs.map (fun c => c.qubo.linear (inputIndex k c.auxiliaryCount u))).sum := by
      congr 1
      apply List.map_congr_left
      intro c _
      exact pullback_primary_linear_at_injective n k c.auxiliaryCount w hw c.qubo u
    rw [he,←polynomial_family_logical_linear_sum]
    exact hb (inputIndex k _ u)
  · have hz (c : PolynomialConstraint k) :
        (polynomialConstraintPullback w c).qubo.linear
          (inputIndex n (polynomialConstraintPullback w c).auxiliaryCount v)=0 :=
      pullback_primary_linear_outside_image n k c.auxiliaryCount w c.qubo v hv
    simp only [List.map_congr_left (fun c _ => hz c)]
    simp

/-- All key sizes reuse the accepted exact key-schedule mathematics; the
structural basis4/basis0 algorithms are identified with those same polynomials. -/
theorem aes_structural_selected_key_family_diagonal_bound (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  rw [aes_structural_selected_key_polynomial_source,aes_selected_key_polynomial_source]
  have h := polynomial_family_data_diagonal_bound
    (aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size) 14003
    (selected_key_schedule_all_diagonal_bound_14003 size)
  rw [aes_key_schedule_polynomial_data] at h
  exact h

/-- Actual initial, normal and final polynomial members retain their proved
logical/private budgets, with no semantic certificate argument. -/
theorem aes_inverse_round_local_polynomial_diagonal_bounds {a : Nat} (q : Quadratic (16+a))
    (hn : (∀ i, ((aesInverseNormalPolynomial q).linear
      (inputIndex 384 (256+((a*16+512)+128)) i)).natAbs≤11559) ∧
      (∀ i, ((aesInverseNormalPolynomial q).linear i).natAbs≤234808))
    (hlast : (∀ i, ((aesInverseLastPolynomial q).linear
      (inputIndex 384 (128+(a*16+128)) i)).natAbs≤7) ∧
      (∀ i, ((aesInverseLastPolynomial q).linear i).natAbs≤234808))
    (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) :
    let c := aesInverseRoundLocalPolynomialData q size r
    (∀ i, (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559) ∧
    (∀ i, (c.qubo.linear i).natAbs≤234808) := by
  let P (c : PolynomialConstraint 384) : Prop :=
    (∀ i, (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559) ∧
    (∀ i, (c.qubo.linear i).natAbs≤234808)
  change P (aesInverseRoundLocalPolynomialData q size r)
  by_cases h0 : r.val=0
  · have he : aesInverseRoundLocalPolynomialData q size r=
        (⟨128,aesAddRoundKeyQubo⟩ : PolynomialConstraint 384) := by
      exact ite_eq_left h0
    apply (congrArg P he).mpr
    constructor
    · intro i
      change (aesAddRoundKeyQubo.linear (inputIndex 384 128 i)).natAbs≤11559
      rw [aes_add_round_key_logical_diagonal]
      decide
    · intro i
      exact (aes_add_round_key_coefficient_bounds.1 i).trans (by decide)
  · by_cases hl : r.val=aesRoundCount size
    · have he : aesInverseRoundLocalPolynomialData q size r=
          (⟨128+(a*16+128),aesInverseLastPolynomial q⟩ : PolynomialConstraint 384) := by
        exact (ite_eq_right h0).trans (ite_eq_left hl)
      apply (congrArg P he).mpr
      exact ⟨fun i => (hlast.1 i).trans (by decide),
        hlast.2⟩
    · have he : aesInverseRoundLocalPolynomialData q size r=
          (⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩ : PolynomialConstraint 384) := by
        exact (ite_eq_right h0).trans (ite_eq_right hl)
      exact (congrArg P he).mpr ⟨hn.1,
        hn.2⟩

/-- Every numerical premise is discharged for the actual structural byte. -/
theorem aes_structural_inverse_round_local_diagonal_bounds (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) :
    let c := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    (∀ i, (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559) ∧
    (∀ i, (c.qubo.linear i).natAbs≤234808) := by
  exact aes_inverse_round_local_polynomial_diagonal_bounds aesStructuralInverse34Polynomial
    ⟨aes_structural_inverse34_round_coefficient_bounds.1,
      aes_structural_inverse34_round_coefficient_bounds.2.1⟩
    ⟨aes_structural_inverse34_round_coefficient_bounds.2.2.2.1,
      aes_structural_inverse34_round_coefficient_bounds.2.2.2.2.1⟩ size r

/-- The entire shared logical sum is bounded: at most15actual rounds each
contribute11559, and the key family contributes14003. No contribution is discarded. -/
theorem aes_structural_inverse_cipher_logical_diagonal_bound (size : AesKeySize)
    (v : Fin (aesCipherLogicalCount size)) :
    let cs := aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
    ((polynomialFamilyQubo cs).linear (inputIndex _ _ v)).natAbs≤187388 := by
  let ks := aesCipherKeyPolynomialData (aesStructuralSelectedKeyPolynomial size) size
  let rs := aesInverseRoundsPolynomialData aesStructuralInverse34Polynomial size
  have hk : ((polynomialFamilyQubo ks).linear (inputIndex _ _ v)).natAbs≤14003 := by
    exact polynomial_family_pullback_logical_diagonal_bound
      (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128))
      (by intro i j h; exact Fin.ext (congrArg (fun u : Fin (aesCipherLogicalCount size) => u.val) h))
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size) 14003
      (aes_structural_selected_key_family_diagonal_bound size) v
  have hr (r : Fin (aesRoundCount size+1)) :
      let c := aesInverseRoundPolynomialData aesStructuralInverse34Polynomial size r
      (c.qubo.linear (inputIndex _ _ v)).natAbs≤11559 := by
    let c := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    have h := lifted_primary_linear_bound (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r) c.qubo 11559
      (aes_structural_inverse_round_local_diagonal_bounds size r).1 v
    change ((pullbackPrimaryQubo (aesCipherLogicalCount size) 384 c.auxiliaryCount
      (aesCipherRoundWires size r) c.qubo).linear (inputIndex _ c.auxiliaryCount v)).natAbs≤11559
    rw [←qubo_lift_eq_primary_pullback]
    exact h
  have hrs : ((polynomialFamilyQubo rs).linear (inputIndex _ _ v)).natAbs≤173385 := by
    rw [polynomial_family_logical_linear_sum]
    change ((List.ofFn (aesInverseRoundPolynomialData aesStructuralInverse34Polynomial size)).map
      (fun c : PolynomialConstraint (aesCipherLogicalCount size) => c.qubo.linear (inputIndex _ c.auxiliaryCount v))).sum.natAbs≤173385
    rw [List.map_ofFn]
    change ((List.ofFn (fun r : Fin (aesRoundCount size+1) =>
      (aesInverseRoundPolynomialData aesStructuralInverse34Polynomial size r).qubo.linear
        (inputIndex _ _ v))).sum).natAbs≤173385
    have h := list_diagonal_budget_sum (List.finRange (aesRoundCount size+1))
      (fun r => (aesInverseRoundPolynomialData aesStructuralInverse34Polynomial size r).qubo.linear
        (inputIndex _ _ v)) (fun _ => 11559) (fun r _ => hr r)
    have hb : ((List.finRange (aesRoundCount size+1)).map (fun _ => 11559)).sum≤173385 := by
      cases size <;> decide
    simpa only [List.ofFn_eq_map] using h.trans hb
  have he : (polynomialFamilyQubo (ks++rs)).linear (inputIndex _ _ v)=
      (polynomialFamilyQubo ks).linear (inputIndex _ _ v)+
      (polynomialFamilyQubo rs).linear (inputIndex _ _ v) := by
    rw [polynomial_family_logical_linear_sum,polynomial_family_logical_linear_sum,
      polynomial_family_logical_linear_sum,List.map_append,List.sum_append]
  change ((polynomialFamilyQubo (ks++rs)).linear (inputIndex _ _ v)).natAbs≤187388
  rw [he]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add hk hrs)

/-- Full-family private coefficients retain their owner bound even though
logical wires are shared by key and round polynomials. -/
theorem aes_structural_inverse_cipher_private_diagonal_bound (size : AesKeySize) :
    let cs := aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
    ∀ i, ((polynomialFamilyQubo cs).linear (auxIndex _ _ i)).natAbs≤234808 := by
  apply polynomial_family_auxiliary_linear_bound_general _ 234808
  intro c hc i
  rcases List.mem_append.mp hc with hc | hc
  · obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hc
    let u : Fin d.auxiliaryCount := i
    change ((pullbackPrimaryQubo _ _ d.auxiliaryCount
      (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)) d.qubo).linear
      (auxIndex _ d.auxiliaryCount u)).natAbs≤234808
    rw [pullback_primary_auxiliary_linear]
    obtain ⟨j,hj⟩ := polynomial_family_auxiliary_value_of_mem
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size) d hd u
    exact (congrArg Int.natAbs hj.symm).trans_le
      ((aes_structural_selected_key_family_diagonal_bound size (auxIndex _ _ j)).trans (by decide))
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    let d := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    let u : Fin d.auxiliaryCount := i
    change ((pullbackPrimaryQubo _ 384 _ (aesCipherRoundWires size r)
      d.qubo).linear
      (auxIndex _ d.auxiliaryCount u)).natAbs≤234808
    rw [pullback_primary_auxiliary_linear]
    exact (aes_structural_inverse_round_local_diagonal_bounds size r).2 _

/-- Every coordinate of the actual flat polynomial generator obeys234808. -/
theorem aes_structural_selected_inverse34_polynomial_diagonal_bound (size : AesKeySize) :
    ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808 := by
  apply existential_primary_all_linear_bound
  apply lifted_all_linear_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
  apply quadratic_all_diagonal_bound_from_parts
  · intro i
    exact (aes_structural_inverse_cipher_logical_diagonal_bound size i).trans (by decide)
  · exact aes_structural_inverse_cipher_private_diagonal_bound size

/-- Exact attained diagonal maximum of the full structural generator, all key
sizes. The upper-pair/doubled symmetric maximum remains a separate obligation. -/
theorem aes_structural_selected_inverse34_polynomial_diagonal_maximum (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808) ∧
    (∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i=234808) :=
  ⟨aes_structural_selected_inverse34_polynomial_diagonal_bound size,
    aes_structural_selected_inverse34_polynomial_diagonal_attained size⟩

end CryptoQUBO
