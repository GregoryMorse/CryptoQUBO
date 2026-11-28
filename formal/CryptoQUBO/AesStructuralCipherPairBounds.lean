module
public import CryptoQUBO.AesStructuralRoundPairOwnership
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- Exact polynomial-data erasure reuses accepted logical-pair mathematics. -/
theorem polynomial_family_data_logical_pair_bound {n : Nat}
    (cs : List (CompiledConstraint n)) (b : Nat)
    (h : ∀ i j : Fin n, i.val<j.val →
      ((constraintFamilyQubo cs).pair (inputIndex n _ i) (inputIndex n _ j)).natAbs≤b) :
    ∀ i j : Fin n, i.val<j.val →
      ((polynomialFamilyQubo (cs.map CompiledConstraint.polynomialData)).pair
        (inputIndex n _ i) (inputIndex n _ j)).natAbs≤b := by
  let P (p : (a : Nat) × List (QTerm (n+a))) : Prop :=
    ∀ i j : Fin n, i.val<j.val →
      ((termsCompile p.2).pair (inputIndex n p.1 i) (inputIndex n p.1 j)).natAbs≤b
  exact (congrArg P (polynomial_family_data_packet cs)).mpr h

/-- Exact selected key family and members, including all Rcon and extra SubWord
branches. Every numerical premise is reused from accepted key mathematics. -/
theorem aes_structural_selected_key_family_pair_bounds (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  rw [aes_structural_selected_key_polynomial_source,aes_selected_key_polynomial_source]
  constructor
  · have h := polynomial_family_data_logical_pair_bound
      (aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
        (aesTowerDefaultInverseKeyByteCertificate size).encodes size) 1330
      (selected_key_schedule_logical_pair_bound_1330 size)
    rw [aes_key_schedule_polynomial_data] at h
    exact h
  · have h : ∀ c∈(aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
        (aesTowerDefaultInverseKeyByteCertificate size).encodes size).map CompiledConstraint.polynomialData,
        ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330 := by
      intro c hc i j hij
      obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hc
      exact selected_key_schedule_member_pair_bound_1330 size d hd i j hij
    rw [aes_key_schedule_polynomial_data] at h
    exact h

/-- Prefix embedding preserves the complete logical pair sum and zeroes pairs
outside its image, without assuming disjointness among family members. -/
theorem polynomial_family_prefix_logical_pair_bound {k m : Nat}
    (cs : List (PolynomialConstraint k)) (b : Nat)
    (hb : ∀ i j : Fin k, i.val<j.val →
      ((polynomialFamilyQubo cs).pair (inputIndex k _ i) (inputIndex k _ j)).natAbs≤b)
    (i j : Fin (k+m)) (hij : i.val<j.val) :
    ((polynomialFamilyQubo (cs.map (polynomialConstraintPullback (inputIndex k m)))).pair
      (inputIndex (k+m) _ i) (inputIndex (k+m) _ j)).natAbs≤b := by
  have hw : Function.Injective (inputIndex k m) := by
    intro u v h
    exact Fin.ext (congrArg (fun t : Fin (k+m) => t.val) h)
  rw [polynomial_family_logical_pair_sum _ _ _ hij]
  simp only [List.map_map,Function.comp_def]
  by_cases hj : j.val<k
  · let u : Fin k := ⟨i.val,by omega⟩
    let v : Fin k := ⟨j.val,hj⟩
    have hi' : inputIndex k m u=i := rfl
    have hj' : inputIndex k m v=j := rfl
    have he : (cs.map (fun c : PolynomialConstraint k =>
        (polynomialConstraintPullback (inputIndex k m) c).qubo.pair
          (inputIndex (k+m) _ i) (inputIndex (k+m) _ j))).sum=
        (cs.map (fun c => c.qubo.pair (inputIndex k c.auxiliaryCount u)
          (inputIndex k c.auxiliaryCount v))).sum := by
      congr 1
      apply List.map_congr_left
      intro c _
      have h := pullback_primary_pair_at_injective (k+m) k c.auxiliaryCount
        (inputIndex k m) hw c.qubo u v hij
      rw [hi',hj'] at h
      change (polynomialConstraintPullback (inputIndex k m) c).qubo.pair
        (inputIndex (k+m) _ i) (inputIndex (k+m) _ j)=_ at h
      exact h.trans (by simp only [quadraticCrossCoefficient,inputIndex,
        show u.val<v.val from hij,↓reduceIte])
    rw [he,←polynomial_family_logical_pair_sum _ _ _ (show u.val<v.val from hij)]
    exact hb u v hij
  · have hn : ¬∃ u, inputIndex k m u=j := by
      rintro ⟨u,hu⟩
      have h := congrArg (fun t : Fin (k+m) => t.val) hu
      have hlt := u.isLt
      change u.val=j.val at h
      omega
    have hz (c : PolynomialConstraint k) :
        (polynomialConstraintPullback (inputIndex k m) c).qubo.pair
          (inputIndex (k+m) _ i) (inputIndex (k+m) _ j)=0 :=
      pullback_primary_pair_outside_right (k+m) k c.auxiliaryCount
        (inputIndex k m) c.qubo i j hij hn
    simp only [List.map_congr_left (fun c _ => hz c)]
    simp

/-- Injective polynomial pullback preserves mixed and private pair budgets. -/
theorem polynomial_constraint_pullback_private_pair_bounds {n k : Nat}
    (w : Fin k → Fin n) (hw : Function.Injective w) (c : PolynomialConstraint k) (b : Nat)
    (hb : ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤b) :
    (∀ i : Fin n, ∀ j : Fin (polynomialConstraintPullback w c).auxiliaryCount,
      ((polynomialConstraintPullback w c).qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs≤b) ∧
    (∀ i j : Fin (polynomialConstraintPullback w c).auxiliaryCount, i.val<j.val →
      ((polynomialConstraintPullback w c).qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs≤b) := by
  constructor
  · intro i j
    change Fin c.auxiliaryCount at j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (inputIndex n _ i) (auxIndex n _ j)).natAbs≤b
    by_cases hi : ∃ u, w u=i
    · obtain ⟨u,rfl⟩ := hi
      rw [pullback_primary_mixed_pair_at_injective _ _ _ _ hw]
      exact hb _ _ (by have h:=u.isLt; simp only [inputIndex,auxIndex]; omega)
    · rw [pullback_primary_mixed_pair_outside _ _ _ _ _ _ _ hi]
      exact Nat.zero_le b
  · intro i j hij
    change Fin c.auxiliaryCount at i j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (auxIndex n _ i) (auxIndex n _ j)).natAbs≤b
    rw [pullback_primary_auxiliary_pair n k c.auxiliaryCount w c.qubo i j hij]
    exact hb _ _ (by simp only [auxIndex]; omega)

/-- The entire actual logical pair sum adds key1330 to the unique nonzero
round contribution441284. No round-count or family-size multiplier is used. -/
theorem aes_structural_inverse_cipher_logical_pair_bound (size : AesKeySize)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    let cs := aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
    ((polynomialFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614 := by
  let ks := aesCipherKeyPolynomialData (aesStructuralSelectedKeyPolynomial size) size
  let rs := aesInverseRoundsPolynomialData aesStructuralInverse34Polynomial size
  have hk : ((polynomialFamilyQubo ks).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 :=
    polynomial_family_prefix_logical_pair_bound
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size) 1330
      (aes_structural_selected_key_family_pair_bounds size).1 i j hij
  have hr := aes_structural_inverse_round_family_logical_pair_bound size i j hij
  have he : (polynomialFamilyQubo (ks++rs)).pair (inputIndex _ _ i) (inputIndex _ _ j)=
      (polynomialFamilyQubo ks).pair (inputIndex _ _ i) (inputIndex _ _ j)+
      (polynomialFamilyQubo rs).pair (inputIndex _ _ i) (inputIndex _ _ j) := by
    rw [polynomial_family_logical_pair_sum _ _ _ hij,polynomial_family_logical_pair_sum _ _ _ hij,
      polynomial_family_logical_pair_sum _ _ _ hij,List.map_append,List.sum_append]
  change ((polynomialFamilyQubo (ks++rs)).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614
  rw [he]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add hk hr)

/-- Actual private pairs retain one key/round owner, including mixed pairs. -/
theorem aes_structural_inverse_cipher_member_private_pair_bounds (size : AesKeySize)
    (c : PolynomialConstraint (aesCipherLogicalCount size))
    (hc : c∈aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size) :
    (∀ i : Fin (aesCipherLogicalCount size), ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs≤441284) ∧
    (∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs≤441284) := by
  rcases List.mem_append.mp hc with hc | hc
  · obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hc
    apply polynomial_constraint_pullback_private_pair_bounds
      (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128))
      (by intro u v h; exact Fin.ext (congrArg (fun t : Fin (aesCipherLogicalCount size) => t.val) h)) d 441284
    intro i j hij
    exact ((aes_structural_selected_key_family_pair_bounds size).2 d hd i j hij).trans (by decide)
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    exact polynomial_constraint_pullback_private_pair_bounds (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r) 441284
      (aes_inverse_round_local_polynomial_pair_bound aesStructuralInverse34Polynomial
        aes_structural_inverse34_round_coefficient_bounds.2.2.1
        aes_structural_inverse34_round_coefficient_bounds.2.2.2.2.2 size r)

/-- All coordinate classes of the actual family satisfy the merged pair bound. -/
theorem aes_structural_inverse_cipher_all_pair_bound (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((polynomialFamilyQubo (aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size)).pair i j).natAbs≤442614 := by
  let cs := aesInverseCipherPolynomialData
    (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
  have h := polynomial_family_all_coefficient_bounds cs 234808 442614
    (fun i => by
      have h := aes_structural_inverse_cipher_logical_diagonal_bound size i
      change ((polynomialFamilyQubo cs).linear (inputIndex _ _ i)).natAbs≤187388 at h
      rw [polynomial_family_logical_linear_sum] at h
      exact h.trans (by decide))
    (fun i j hij => by
      have h := aes_structural_inverse_cipher_logical_pair_bound size i j hij
      change ((polynomialFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614 at h
      rw [polynomial_family_logical_pair_sum _ _ _ hij] at h
      exact h)
    (fun c hc i => by
      obtain ⟨j,hj⟩ := polynomial_family_auxiliary_value_of_mem cs c hc i
      exact (congrArg Int.natAbs hj.symm).trans_le
        (aes_structural_inverse_cipher_private_diagonal_bound size j))
    (fun c hc i j => ((aes_structural_inverse_cipher_member_private_pair_bounds size c hc).1 i j).trans (by decide))
    (fun c hc i j hij => ((aes_structural_inverse_cipher_member_private_pair_bounds size c hc).2 i j hij).trans (by decide))
  exact h.2

/-- The actual flat generator preserves all pair bounds under its exact wire bijection. -/
theorem aes_structural_selected_inverse34_polynomial_pair_bound (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedInverse34PolynomialQubo size).pair i j).natAbs≤442614 := by
  apply existential_primary_all_pair_bound
  apply lifted_all_pair_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
  exact aes_structural_inverse_cipher_all_pair_bound size

/-- Full doubled symmetric maximum, all key sizes, with an actual positive
attaining entry. Shared coefficients are added before taking the maximum. -/
theorem aes_structural_selected_inverse34_polynomial_symmetric_maximum (size : AesKeySize) :
    (∀ i j, (if i=j then 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesStructuralSelectedInverse34PolynomialQubo size).pair i j
      else (aesStructuralSelectedInverse34PolynomialQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i=469616) := by
  obtain ⟨w,hw⟩ := aes_structural_selected_inverse34_polynomial_diagonal_attained size
  have h := coefficient_twice_symmetric_bound_attained _ 234808
    (aesStructuralSelectedInverse34PolynomialQubo size)
    (aes_structural_selected_inverse34_polynomial_diagonal_bound size)
    (fun i j hij => (aes_structural_selected_inverse34_polynomial_pair_bound size i j hij).trans (by decide)) w hw
  exact ⟨h.1,⟨w,h.2⟩⟩

/-- Actual selected structural generator: the complete metric contract. -/
theorem aes_structural_selected_inverse34_polynomial_direct_metrics (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val → ((aesStructuralSelectedInverse34PolynomialQubo size).pair i j).natAbs≤442614) ∧
    (∀ i j, (if i=j then 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesStructuralSelectedInverse34PolynomialQubo size).pair i j
      else (aesStructuralSelectedInverse34PolynomialQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i=469616) :=
  ⟨aes_structural_selected_inverse34_polynomial_diagonal_bound size,
    aes_structural_selected_inverse34_polynomial_pair_bound size,
    (aes_structural_selected_inverse34_polynomial_symmetric_maximum size).1,
    (aes_structural_selected_inverse34_polynomial_symmetric_maximum size).2⟩

end CryptoQUBO
