module
public import CryptoQUBO.AesComposedStructuralCipherBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

theorem aes_inverse_normal_polynomial_coefficient_bounds_compact {a : Nat} (q : Quadratic (16+a))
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
      aesSourceInverseRoundMixLift 234808 6 11552 hs (fun i => (hm i).trans (by omega)) hsl hml (by omega)
    have hsml := shared_pair_primary_linear_bound (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseRoundMixLift 6 11552 hsl hml
    constructor
    · exact shared_pair_primary_linear_bound
        (quboSharedPair (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift)
        aesSourceInverseRoundAddLift 11558 1 hsml hal
    · exact shared_pair_all_linear_bound
        (quboSharedPair (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift)
        aesSourceInverseRoundAddLift 234808 11558 1 hsm (fun i => (ha i).trans (by omega)) hsml hal (by omega)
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

theorem aes_inverse_last_polynomial_coefficient_bounds_compact {a : Nat} (q : Quadratic (16+a))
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
        aesSourceInverseLastRoundAddLift 234808 6 1 hs (fun i => (ha i).trans (by omega)) hsl hal (by omega)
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

end CryptoQUBO
