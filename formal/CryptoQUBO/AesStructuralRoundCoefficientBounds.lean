module
public import CryptoQUBO.AesStructuralByteCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- Polynomial-only normal-round composition. Shared logical coefficients add;
private coefficients retain their unique owner. No semantic byte certificate is a premise. -/
theorem aes_inverse_normal_polynomial_coefficient_bounds {a : Nat} (q : Quadratic (16+a))
    (hb : ∀ i, ((aesSboxLayerQubo q).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo q).linear (inputIndex 256 (a*16) i)).natAbs≤6)
    (hp : ∀ i j, i.val<j.val → ((aesSboxLayerQubo q).pair i j).natAbs≤418176) :
    (∀ i, ((aesInverseNormalPolynomial q).linear (inputIndex 384 (256+((a*16+512)+128)) i)).natAbs≤11559) ∧
    (∀ i, ((aesInverseNormalPolynomial q).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val → ((aesInverseNormalPolynomial q).pair i j).natAbs≤441284) := by
  have hd : (∀ i, ((aesInverseNormalLogicalPolynomial q).linear
      (inputIndex 640 ((a*16+512)+128) i)).natAbs≤11559) ∧
      (∀ i, ((aesInverseNormalLogicalPolynomial q).linear i).natAbs≤234808) := by
    have hs := lifted_all_linear_bound aesSourceInverseRoundSubWires
      aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo q) 234808 hb
    have hsl := lifted_primary_linear_bound aesSourceInverseRoundSubWires
      aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo q) 6 hl
    have hm := lifted_all_linear_bound (a:=512) aesSourceInverseRoundMixWires
      aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
      11552 aes_mix_inverse_layer_linear_bound
    have hml := lifted_primary_linear_bound (a:=512) aesSourceInverseRoundMixWires
      aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
      11552 (fun i => aes_mix_inverse_layer_linear_bound (inputIndex 256 512 i))
    have ha := lifted_all_linear_bound (a:=128) aesSourceInverseRoundAddWires
      aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 4 aes_add_round_key_coefficient_bounds.1
    have hal := lifted_primary_linear_bound (a:=128) aesSourceInverseRoundAddWires
      aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 1 (fun i => by
        rw [aes_add_round_key_logical_diagonal]; exact Nat.le_refl _)
    have hsm := shared_pair_all_linear_bound (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseRoundMixLift 234808 6 11552 hs (fun i => (hm i).trans (by decide)) hsl hml (by decide)
    have hsml := shared_pair_primary_linear_bound (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseRoundMixLift 6 11552 hsl hml
    constructor
    · exact shared_pair_primary_linear_bound
        (quboSharedPair (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift)
        aesSourceInverseRoundAddLift 11558 1 hsml hal
    · exact shared_pair_all_linear_bound
        (quboSharedPair (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift)
        aesSourceInverseRoundAddLift 234808 11558 1 hsm (fun i => (ha i).trans (by decide)) hsml hal (by decide)
  have hpair : ∀ i j, i.val<j.val →
      ((aesInverseNormalLogicalPolynomial q).pair i j).natAbs≤441284 := by
    intro i j hij
    have hs := lifted_all_pair_bound aesSourceInverseRoundSubWires
      aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo q) 418176 hp
    have hm := lifted_all_pair_bound (a:=512) aesSourceInverseRoundMixWires
      aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
      23104 aes_mix_inverse_layer_pair_bound
    have ha := lifted_all_pair_bound (a:=128) aesSourceInverseRoundAddWires
      aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 4
      (fun i j _ => aes_add_round_key_coefficient_bounds.2 i j)
    have hsm := shared_pair_all_pair_bound (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseRoundMixLift 418176 23104 hs hm
    exact shared_pair_all_pair_bound
      (quboSharedPair (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift)
      aesSourceInverseRoundAddLift 441280 4 hsm ha i j hij
  exact ⟨existential_primary_external_linear_bound 384 256 ((a*16+512)+128)
      (aesInverseNormalLogicalPolynomial q) 11559 hd.1,
    existential_primary_all_linear_bound 384 256 ((a*16+512)+128)
      (aesInverseNormalLogicalPolynomial q) 234808 hd.2,
    existential_primary_all_pair_bound 384 256 ((a*16+512)+128)
      (aesInverseNormalLogicalPolynomial q) 441284 hpair⟩

/-- Polynomial-only last-round composition. Shared logical coefficients add;
private coefficients retain their unique owner. No semantic byte certificate is a premise. -/
theorem aes_inverse_last_polynomial_coefficient_bounds {a : Nat} (q : Quadratic (16+a))
    (hb : ∀ i, ((aesSboxLayerQubo q).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo q).linear (inputIndex 256 (a*16) i)).natAbs≤6)
    (hp : ∀ i j, i.val<j.val → ((aesSboxLayerQubo q).pair i j).natAbs≤418176) :
    (∀ i, ((aesInverseLastPolynomial q).linear (inputIndex 384 (128+(a*16+128)) i)).natAbs≤7) ∧
    (∀ i, ((aesInverseLastPolynomial q).linear i).natAbs≤234808) ∧
    (∀ i j, i.val<j.val → ((aesInverseLastPolynomial q).pair i j).natAbs≤418180) := by
  have hd : (∀ i, ((aesInverseLastLogicalPolynomial q).linear
      (inputIndex 512 (a*16+128) i)).natAbs≤7) ∧
      (∀ i, ((aesInverseLastLogicalPolynomial q).linear i).natAbs≤234808) := by
    have hs := lifted_all_linear_bound aesSourceInverseLastRoundSubWires
      aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo q) 234808 hb
    have hsl := lifted_primary_linear_bound aesSourceInverseLastRoundSubWires
      aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo q) 6 hl
    have ha := lifted_all_linear_bound (a:=128) aesSourceInverseLastRoundAddWires
      aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 4 aes_add_round_key_coefficient_bounds.1
    have hal := lifted_primary_linear_bound (a:=128) aesSourceInverseLastRoundAddWires
      aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 1 (fun i => by
        rw [aes_add_round_key_logical_diagonal]; exact Nat.le_refl _)
    constructor
    · exact shared_pair_primary_linear_bound (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q))
        aesSourceInverseLastRoundAddLift 6 1 hsl hal
    · exact shared_pair_all_linear_bound (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q))
        aesSourceInverseLastRoundAddLift 234808 6 1 hs (fun i => (ha i).trans (by decide)) hsl hal (by decide)
  have hpair : ∀ i j, i.val<j.val →
      ((aesInverseLastLogicalPolynomial q).pair i j).natAbs≤418180 := by
    intro i j hij
    have hs := lifted_all_pair_bound aesSourceInverseLastRoundSubWires
      aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo q) 418176 hp
    have ha := lifted_all_pair_bound (a:=128) aesSourceInverseLastRoundAddWires
      aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 4
      (fun i j _ => aes_add_round_key_coefficient_bounds.2 i j)
    exact shared_pair_all_pair_bound (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseLastRoundAddLift 418176 4 hs ha i j hij
  exact ⟨existential_primary_external_linear_bound 384 128 (a*16+128)
      (aesInverseLastLogicalPolynomial q) 7 hd.1,
    existential_primary_all_linear_bound 384 128 (a*16+128)
      (aesInverseLastLogicalPolynomial q) 234808 hd.2,
    existential_primary_all_pair_bound 384 128 (a*16+128)
      (aesInverseLastLogicalPolynomial q) 418180 hpair⟩

/-- Sixteen disjoint structural bytes preserve the byte bounds; only their
logical input/output diagonals use the small interval bound. -/
theorem aes_structural_inverse34_layer_coefficient_bounds :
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
  exact ⟨qubo_disjoint_block_linear_bound aesSboxLayerWires
      (aes_sbox_layer_full_wires_joint_injective 125) (fun _ => aesStructuralInverse34Polynomial)
      234808 (fun _ => aes_structural_inverse34_coefficient_bounds.1),
    aes_sbox_layer_primary_linear_bound aesStructuralInverse34Polynomial 6 hport,
    qubo_disjoint_block_pair_bound aesSboxLayerWires
      (aes_sbox_layer_full_wires_joint_injective 125) (fun _ => aesStructuralInverse34Polynomial)
      418176 (fun _ => aes_structural_inverse34_coefficient_bounds.2.1)⟩

/-- Actual normal and final structural rounds: every numerical premise is
proved for the selected gate layout, including the shared-wire sums. -/
theorem aes_structural_inverse34_round_coefficient_bounds :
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
  obtain ⟨hb,hl,hp⟩ := aes_structural_inverse34_layer_coefficient_bounds
  obtain ⟨hn1,hn2,hn3⟩ := aes_inverse_normal_polynomial_coefficient_bounds
    aesStructuralInverse34Polynomial hb hl hp
  obtain ⟨he1,he2,he3⟩ := aes_inverse_last_polynomial_coefficient_bounds
    aesStructuralInverse34Polynomial hb hl hp
  exact ⟨hn1,hn2,hn3,he1,he2,he3⟩

end CryptoQUBO
