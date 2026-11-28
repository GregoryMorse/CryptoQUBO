module
public import CryptoQUBO.AesGenericMixRoundBounds
@[expose] public section
set_option autoImplicit false
set_option maxErrors 1
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial
theorem aes_sbox_layer_coefficient_bounds_generic {a : Nat} (q : Quadratic (16+a)) (D B P : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D)
    (hl : ∀ i, (q.linear (inputIndex 16 a i)).natAbs≤B)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    (∀ i, ((aesSboxLayerQubo q).linear i).natAbs≤D) ∧
    (∀ i, ((aesSboxLayerQubo q).linear (inputIndex 256 (a*16) i)).natAbs≤B) ∧
    (∀ i j, i.val<j.val → ((aesSboxLayerQubo q).pair i j).natAbs≤P) := by
  exact ⟨qubo_disjoint_block_linear_bound aesSboxLayerWires
      (aes_sbox_layer_full_wires_joint_injective a) (fun _ => q) D (fun _ => hd),
    aes_sbox_layer_primary_linear_bound q B hl,
    qubo_disjoint_block_pair_bound aesSboxLayerWires
      (aes_sbox_layer_full_wires_joint_injective a) (fun _ => q) P (fun _ => hp)⟩

theorem aes_structural_inverse34_layer_coefficient_bounds_generic_layer :
    (∀ i, ((aesSboxLayerQubo aesStructuralInverse34Polynomial).linear i).natAbs≤234808) ∧
    (∀ i, ((aesSboxLayerQubo aesStructuralInverse34Polynomial).linear
      (inputIndex 256 (125*16) i)).natAbs≤6) ∧
    (∀ i j, i.val<j.val →
      ((aesSboxLayerQubo aesStructuralInverse34Polynomial).pair i j).natAbs≤418176) := by
  have hport (i : Fin 16) :
      (aesStructuralInverse34Polynomial.linear (inputIndex 16 125 i)).natAbs≤6 := by
    by_cases hi : i.val<8
    · have h := (aes_structural_inverse34_port_intervals ⟨i.val,hi⟩).1
      change -6≤aesStructuralInverse34Polynomial.linear (inputIndex 16 125 i) ∧
        aesStructuralInverse34Polynomial.linear (inputIndex 16 125 i)≤1 at h
      omega
    · let u : Fin 8 := ⟨i.val-8,by have h := i.isLt; omega⟩
      have h := (aes_structural_inverse34_port_intervals u).2
      have he : (inputIndex 16 125 i : Fin 141)=⟨8+u.val,by have h:=u.isLt; omega⟩ := by
        apply Fin.ext
        simp only [inputIndex,u]
        omega
      rw [he]
      omega
  exact aes_sbox_layer_coefficient_bounds_generic (a:=125) aesStructuralInverse34Polynomial
    234808 6 418176 aes_structural_inverse34_coefficient_bounds.1 hport
    aes_structural_inverse34_coefficient_bounds.2.1

theorem aes_structural_inverse34_round_coefficient_bounds_generic_layer :
    (∀ i, ((aesInverseNormalPolynomial aesStructuralInverse34Polynomial).linear
      (inputIndex 384 (256+((125*16+512)+128)) i)).natAbs≤11559) ∧
    (∀ i, ((aesInverseNormalPolynomial aesStructuralInverse34Polynomial).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val →
      ((aesInverseNormalPolynomial aesStructuralInverse34Polynomial).pair i j).natAbs≤441284) ∧
    (∀ i, ((aesInverseLastPolynomial aesStructuralInverse34Polynomial).linear
      (inputIndex 384 (128+(125*16+128)) i)).natAbs≤7) ∧
    (∀ i, ((aesInverseLastPolynomial aesStructuralInverse34Polynomial).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val →
      ((aesInverseLastPolynomial aesStructuralInverse34Polynomial).pair i j).natAbs≤418180) := by
  obtain ⟨hb,hl,hp⟩ := aes_structural_inverse34_layer_coefficient_bounds_generic_layer
  obtain ⟨hn1,hn2,hn3⟩ := aes_inverse_normal_polynomial_coefficient_bounds_generic_mix
    aesStructuralInverse34Polynomial hb hl hp
  obtain ⟨he1,he2,he3⟩ := aes_inverse_last_polynomial_coefficient_bounds
    aesStructuralInverse34Polynomial hb hl hp
  exact ⟨hn1,hn2,hn3,he1,he2,he3⟩
theorem aes_structural_inverse_round_local_diagonal_bounds_generic_layer (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) :
    let c := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    (∀ i, (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559) ∧
    (∀ i, (c.qubo.linear i).natAbs≤234808) := by
  exact aes_inverse_round_local_polynomial_diagonal_bounds aesStructuralInverse34Polynomial
    ⟨aes_structural_inverse34_round_coefficient_bounds_generic_layer.1,
      aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.1⟩
    ⟨aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.2.1,
      aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.2.2.1⟩ size r
theorem aes_structural_inverse_cipher_logical_diagonal_bound_composed_generic_layer (size : AesKeySize)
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
      (aes_structural_selected_key_family_diagonal_composed size) v
  have hr (r : Fin (aesRoundCount size+1)) :
      let c := aesInverseRoundPolynomialData aesStructuralInverse34Polynomial size r
      (c.qubo.linear (inputIndex _ _ v)).natAbs≤11559 := by
    let c := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    have h := lifted_primary_linear_bound (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r) c.qubo 11559
      (aes_structural_inverse_round_local_diagonal_bounds_generic_layer size r).1 v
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
theorem aes_structural_inverse_cipher_private_diagonal_bound_composed_generic_layer (size : AesKeySize) :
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
      ((aes_structural_selected_key_family_diagonal_composed size (auxIndex _ _ j)).trans (by decide))
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    let d := aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r
    let u : Fin d.auxiliaryCount := i
    change ((pullbackPrimaryQubo _ 384 _ (aesCipherRoundWires size r)
      d.qubo).linear
      (auxIndex _ d.auxiliaryCount u)).natAbs≤234808
    rw [pullback_primary_auxiliary_linear]
    exact (aes_structural_inverse_round_local_diagonal_bounds_generic_layer size r).2 _
theorem aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer (size : AesKeySize) :
    ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808 := by
  apply existential_primary_all_linear_bound
  apply lifted_all_linear_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
  apply quadratic_all_diagonal_bound_from_parts
  · intro i
    exact (aes_structural_inverse_cipher_logical_diagonal_bound_composed_generic_layer size i).trans (by decide)
  · exact aes_structural_inverse_cipher_private_diagonal_bound_composed_generic_layer size
theorem aes_structural_selected_inverse34_polynomial_diagonal_maximum_composed_generic_layer (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808) ∧
    (∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i=234808) :=
  ⟨aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer size,
    aes_structural_selected_inverse34_polynomial_diagonal_attained size⟩
theorem aes_structural_inverse_round_family_logical_pair_bound_generic_layer (size : AesKeySize)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((polynomialFamilyQubo (aesInverseRoundsPolynomialData aesStructuralInverse34Polynomial size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441284 :=
  aes_inverse_round_polynomial_family_logical_pair_bound aesStructuralInverse34Polynomial size
    (aes_inverse_round_local_polynomial_pair_bound aesStructuralInverse34Polynomial
      aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.1
      aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.2.2.2 size) i j hij
theorem aes_structural_inverse_cipher_logical_pair_bound_composed_generic_layer (size : AesKeySize)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    let cs := aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
    ((polynomialFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614 := by
  let ks := aesCipherKeyPolynomialData (aesStructuralSelectedKeyPolynomial size) size
  let rs := aesInverseRoundsPolynomialData aesStructuralInverse34Polynomial size
  have hk : ((polynomialFamilyQubo ks).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 :=
    polynomial_family_prefix_logical_pair_bound
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size) 1330
      (aes_structural_selected_key_family_pair_bounds_generic size).1 i j hij
  have hr := aes_structural_inverse_round_family_logical_pair_bound_generic_layer size i j hij
  have he : (polynomialFamilyQubo (ks++rs)).pair (inputIndex _ _ i) (inputIndex _ _ j)=
      (polynomialFamilyQubo ks).pair (inputIndex _ _ i) (inputIndex _ _ j)+
      (polynomialFamilyQubo rs).pair (inputIndex _ _ i) (inputIndex _ _ j) := by
    rw [polynomial_family_logical_pair_sum _ _ _ hij,polynomial_family_logical_pair_sum _ _ _ hij,
      polynomial_family_logical_pair_sum _ _ _ hij,List.map_append,List.sum_append]
  change ((polynomialFamilyQubo (ks++rs)).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614
  rw [he]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add hk hr)
theorem aes_structural_inverse_cipher_member_private_pair_bounds_composed_generic_layer (size : AesKeySize)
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
    exact ((aes_structural_selected_key_family_pair_bounds_generic size).2 d hd i j hij).trans (by decide)
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    exact polynomial_constraint_pullback_private_pair_bounds (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesInverseRoundLocalPolynomialData aesStructuralInverse34Polynomial size r) 441284
      (aes_inverse_round_local_polynomial_pair_bound aesStructuralInverse34Polynomial
        aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.1
        aes_structural_inverse34_round_coefficient_bounds_generic_layer.2.2.2.2.2 size r)
theorem aes_structural_inverse_cipher_all_pair_bound_composed_generic_layer (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((polynomialFamilyQubo (aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size)).pair i j).natAbs≤442614 := by
  let cs := aesInverseCipherPolynomialData
    (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
  have h := polynomial_family_all_coefficient_bounds cs 234808 442614
    (fun i => by
      have h := aes_structural_inverse_cipher_logical_diagonal_bound_composed_generic_layer size i
      change ((polynomialFamilyQubo cs).linear (inputIndex _ _ i)).natAbs≤187388 at h
      rw [polynomial_family_logical_linear_sum] at h
      exact h.trans (by decide))
    (fun i j hij => by
      have h := aes_structural_inverse_cipher_logical_pair_bound_composed_generic_layer size i j hij
      change ((polynomialFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614 at h
      rw [polynomial_family_logical_pair_sum _ _ _ hij] at h
      exact h)
    (fun c hc i => by
      obtain ⟨j,hj⟩ := polynomial_family_auxiliary_value_of_mem cs c hc i
      exact (congrArg Int.natAbs hj.symm).trans_le
        (aes_structural_inverse_cipher_private_diagonal_bound_composed_generic_layer size j))
    (fun c hc i j => ((aes_structural_inverse_cipher_member_private_pair_bounds_composed_generic_layer size c hc).1 i j).trans (by decide))
    (fun c hc i j hij => ((aes_structural_inverse_cipher_member_private_pair_bounds_composed_generic_layer size c hc).2 i j hij).trans (by decide))
  exact h.2
theorem aes_structural_selected_inverse34_polynomial_pair_bound_composed_generic_layer (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedInverse34PolynomialQubo size).pair i j).natAbs≤442614 := by
  apply existential_primary_all_pair_bound
  apply lifted_all_pair_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
  exact aes_structural_inverse_cipher_all_pair_bound_composed_generic_layer size
theorem aes_structural_selected_inverse34_polynomial_symmetric_maximum_composed_generic_layer (size : AesKeySize) :
    (∀ i j, (if i=j then 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesStructuralSelectedInverse34PolynomialQubo size).pair i j
      else (aesStructuralSelectedInverse34PolynomialQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i=469616) := by
  obtain ⟨w,hw⟩ := aes_structural_selected_inverse34_polynomial_diagonal_attained size
  have h := coefficient_twice_symmetric_bound_attained _ 234808
    (aesStructuralSelectedInverse34PolynomialQubo size)
    (aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer size)
    (fun i j hij => (aes_structural_selected_inverse34_polynomial_pair_bound_composed_generic_layer size i j hij).trans (by decide)) w hw
  exact ⟨h.1,⟨w,h.2⟩⟩
theorem aes_structural_selected_inverse34_polynomial_direct_metrics_composed_generic_layer (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val → ((aesStructuralSelectedInverse34PolynomialQubo size).pair i j).natAbs≤442614) ∧
    (∀ i j, (if i=j then 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesStructuralSelectedInverse34PolynomialQubo size).pair i j
      else (aesStructuralSelectedInverse34PolynomialQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i=469616) :=
  ⟨aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer size,
    aes_structural_selected_inverse34_polynomial_pair_bound_composed_generic_layer size,
    (aes_structural_selected_inverse34_polynomial_symmetric_maximum_composed_generic_layer size).1,
    (aes_structural_selected_inverse34_polynomial_symmetric_maximum_composed_generic_layer size).2⟩
end CryptoQUBO
