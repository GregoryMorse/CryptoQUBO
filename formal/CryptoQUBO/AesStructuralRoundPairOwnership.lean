module
public import CryptoQUBO.AesStructuralCipherDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- Output-register pairs vanish in the actual normal polynomial layout,
for arbitrary byte data. -/
theorem aes_inverse_normal_polynomial_output_pair_zero {a : Nat} (q : Quadratic (16+a))
    (u v : Fin 384) (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesInverseNormalPolynomial q).pair (inputIndex 384 (256+((a*16+512)+128)) u)
      (inputIndex 384 (256+((a*16+512)+128)) v)=0 := by
  let U : Fin (640+((a*16+512)+128)) := inputIndex 640 ((a*16+512)+128) ⟨u.val,by have h:=u.isLt; omega⟩
  let V : Fin (640+((a*16+512)+128)) := inputIndex 640 ((a*16+512)+128) ⟨v.val,by have h:=v.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 256 ((a*16+512)+128)
    (aesInverseNormalLogicalPolynomial q)).2.2 U V huv
  have he : reassociatePrimaryWires 384 256 ((a*16+512)+128) U=inputIndex 384 (256+((a*16+512)+128)) u := by
    apply Fin.ext; rfl
  have hf : reassociatePrimaryWires 384 256 ((a*16+512)+128) V=inputIndex 384 (256+((a*16+512)+128)) v := by
    apply Fin.ext; rfl
  rw [he,hf] at h
  change (aesInverseNormalPolynomial q).pair _ _=_ at h
  rw [h]
  exact aes_source_inverse_normal_round_abstract_key_output_same_register_pair_zero
    u v hu hblock huv (aesSboxLayerQubo q) (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo) aesAddRoundKeyQubo aes_add_round_key_same_register_pair_zero

/-- Output-register pairs vanish in the actual last polynomial layout,
for arbitrary byte data. -/
theorem aes_inverse_last_polynomial_output_pair_zero {a : Nat} (q : Quadratic (16+a))
    (u v : Fin 384) (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesInverseLastPolynomial q).pair (inputIndex 384 (128+(a*16+128)) u)
      (inputIndex 384 (128+(a*16+128)) v)=0 := by
  let U : Fin (512+(a*16+128)) := inputIndex 512 (a*16+128) ⟨u.val,by have h:=u.isLt; omega⟩
  let V : Fin (512+(a*16+128)) := inputIndex 512 (a*16+128) ⟨v.val,by have h:=v.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 128 (a*16+128)
    (aesInverseLastLogicalPolynomial q)).2.2 U V huv
  have he : reassociatePrimaryWires 384 128 (a*16+128) U=inputIndex 384 (128+(a*16+128)) u := by
    apply Fin.ext; rfl
  have hf : reassociatePrimaryWires 384 128 (a*16+128) V=inputIndex 384 (128+(a*16+128)) v := by
    apply Fin.ext; rfl
  rw [he,hf] at h
  change (aesInverseLastPolynomial q).pair _ _=_ at h
  rw [h]
  exact aes_source_inverse_last_round_abstract_key_output_same_register_pair_zero
    u v hu hblock huv (aesSboxLayerQubo q) aesAddRoundKeyQubo aes_add_round_key_same_register_pair_zero

/-- Every local round has zero within-output-register cross coefficients. -/
theorem aes_inverse_round_polynomial_output_cross_zero {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (r : Fin (aesRoundCount size+1)) (u v : Fin 384)
    (hu : 256≤u.val) (hv : 256≤v.val) (hne : u≠v) :
    let c := aesInverseRoundLocalPolynomialData q size r
    quadraticCrossCoefficient c.qubo (inputIndex 384 c.auxiliaryCount u)
      (inputIndex 384 c.auxiliaryCount v)=0 := by
  let P (c : PolynomialConstraint 384) : Prop :=
    ∀ x y : Fin 384, 128≤x.val → x.val/128=y.val/128 → x.val<y.val →
      c.qubo.pair (inputIndex 384 c.auxiliaryCount x) (inputIndex 384 c.auxiliaryCount y)=0
  have hz : P (aesInverseRoundLocalPolynomialData q size r) := by
    by_cases h0 : r.val=0
    · have he : aesInverseRoundLocalPolynomialData q size r=
          (⟨128,aesAddRoundKeyQubo⟩ : PolynomialConstraint 384) := ite_eq_left h0
      apply (congrArg P he).mpr
      intro x y _ hb hxy
      exact aes_add_round_key_same_register_pair_zero x y hxy hb
    · by_cases hl : r.val=aesRoundCount size
      · have he : aesInverseRoundLocalPolynomialData q size r=
            (⟨128+(a*16+128),aesInverseLastPolynomial q⟩ : PolynomialConstraint 384) :=
          (ite_eq_right h0).trans (ite_eq_left hl)
        exact (congrArg P he).mpr (aes_inverse_last_polynomial_output_pair_zero q)
      · have he : aesInverseRoundLocalPolynomialData q size r=
            (⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩ : PolynomialConstraint 384) :=
          (ite_eq_right h0).trans (ite_eq_right hl)
        exact (congrArg P he).mpr (aes_inverse_normal_polynomial_output_pair_zero q)
  let c := aesInverseRoundLocalPolynomialData q size r
  have hne' : u.val≠v.val := fun h => hne (Fin.ext h)
  have hreg : u.val/128=v.val/128 := by have h1:=u.isLt; have h2:=v.isLt; omega
  change quadraticCrossCoefficient c.qubo _ _=0
  unfold quadraticCrossCoefficient
  by_cases huv : (inputIndex 384 c.auxiliaryCount u).val<(inputIndex 384 c.auxiliaryCount v).val
  · rw [ite_eq_left huv]
    exact hz u v (by omega) hreg huv
  · rw [ite_eq_right huv]
    exact hz v u (by omega) hreg.symm (by have ho : ¬u.val<v.val := huv; omega)

theorem aes_inverse_round_polynomial_nonzero_pair_unique {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (r t : Fin (aesRoundCount size+1)) (i j : Fin (aesCipherLogicalCount size))
    (hij : i.val<j.val)
    (hr : let c := aesInverseRoundPolynomialData q size r
      ; c.qubo.pair (inputIndex _ c.auxiliaryCount i) (inputIndex _ c.auxiliaryCount j)≠0)
    (ht : let c := aesInverseRoundPolynomialData q size t
      ; c.qubo.pair (inputIndex _ c.auxiliaryCount i) (inputIndex _ c.auxiliaryCount j)≠0) : r=t := by
  by_contra hrt
  obtain ⟨u,v,hu,hv,hne,hcross⟩ := pullback_primary_nonzero_pair_endpoints
    (aesCipherRoundWires size r) (aes_cipher_round_wires_injective size r)
    (aesInverseRoundLocalPolynomialData q size r).qubo i j hij hr
  obtain ⟨x,y,hx,hy,hne',hcross'⟩ := pullback_primary_nonzero_pair_endpoints
    (aesCipherRoundWires size t) (aes_cipher_round_wires_injective size t)
    (aesInverseRoundLocalPolynomialData q size t).qubo i j hij ht
  have ho := aes_cipher_distinct_round_overlap size r t hrt u x (hu.trans hx.symm)
  have hp := aes_cipher_distinct_round_overlap size r t hrt v y (hv.trans hy.symm)
  rcases ho with ho | ho
  · have huout : 256≤u.val := ho.2.1
    have hvout : 256≤v.val := by rcases hp with hp | hp <;> omega
    exact hcross (aes_inverse_round_polynomial_output_cross_zero q size r u v huout hvout hne)
  · have hxout : 256≤x.val := ho.2.1
    have hyout : 256≤y.val := by rcases hp with hp | hp <;> omega
    exact hcross' (aes_inverse_round_polynomial_output_cross_zero q size t x y hxout hyout hne')

theorem aes_inverse_round_local_polynomial_pair_bound {a : Nat}
    (q : Quadratic (16+a))
    (hn : ∀ i j, i.val<j.val → ((aesInverseNormalPolynomial q).pair i j).natAbs≤441284)
    (hl : ∀ i j, i.val<j.val → ((aesInverseLastPolynomial q).pair i j).natAbs≤418180)
    (size : AesKeySize) (r : Fin (aesRoundCount size+1)) :
    let c := aesInverseRoundLocalPolynomialData q size r
    ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤441284 := by
  let P (c : PolynomialConstraint 384) : Prop := ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤441284
  change P (aesInverseRoundLocalPolynomialData q size r)
  by_cases h0 : r.val=0
  · have he : aesInverseRoundLocalPolynomialData q size r=
        (⟨128,aesAddRoundKeyQubo⟩ : PolynomialConstraint 384) := ite_eq_left h0
    apply (congrArg P he).mpr
    intro i j _
    exact (aes_add_round_key_coefficient_bounds.2 i j).trans (by decide)
  · by_cases hl0 : r.val=aesRoundCount size
    · have he : aesInverseRoundLocalPolynomialData q size r=
          (⟨128+(a*16+128),aesInverseLastPolynomial q⟩ : PolynomialConstraint 384) :=
        (ite_eq_right h0).trans (ite_eq_left hl0)
      apply (congrArg P he).mpr
      intro i j hij
      exact (hl i j hij).trans (by decide)
    · have he : aesInverseRoundLocalPolynomialData q size r=
          (⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩ : PolynomialConstraint 384) :=
        (ite_eq_right h0).trans (ite_eq_right hl0)
      exact (congrArg P he).mpr hn

theorem aes_inverse_round_polynomial_family_logical_pair_bound {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ r i j, let c := aesInverseRoundLocalPolynomialData q size r
      ; i.val<j.val → (c.qubo.pair i j).natAbs≤441284)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((polynomialFamilyQubo (aesInverseRoundsPolynomialData q size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441284 := by
  rw [polynomial_family_logical_pair_sum _ _ _ hij]
  simp only [aesInverseRoundsPolynomialData,List.map_ofFn,Function.comp_def]
  let ls := List.finRange (aesRoundCount size+1)
  have hn : (ls.map Fin.val).Nodup :=
    (List.nodup_finRange _).map (fun u v h => Fin.ext h)
  have h := nodup_nonzero_index_sum_bound ls Fin.val hn
    (fun r => (aesInverseRoundPolynomialData q size r).qubo.pair
      (inputIndex _ _ i) (inputIndex _ _ j)) 441284
    (fun r _ => pullback_primary_logical_pair_bound (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesInverseRoundLocalPolynomialData q size r).qubo 441284 (hb r) i j hij)
    (fun r _ t _ hr ht => congrArg Fin.val
      (aes_inverse_round_polynomial_nonzero_pair_unique q size r t i j hij hr ht))
  simpa only [ls,←List.ofFn_eq_map] using h

/-- Actual round family, all key sizes: no multiplication by round count.
All local numerical premises are proved for the selected structural generator. -/
theorem aes_structural_inverse_round_family_logical_pair_bound (size : AesKeySize)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((polynomialFamilyQubo (aesInverseRoundsPolynomialData aesStructuralInverse34Polynomial size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441284 :=
  aes_inverse_round_polynomial_family_logical_pair_bound aesStructuralInverse34Polynomial size
    (aes_inverse_round_local_polynomial_pair_bound aesStructuralInverse34Polynomial
      aes_structural_inverse34_round_coefficient_bounds.2.2.1
      aes_structural_inverse34_round_coefficient_bounds.2.2.2.2.2 size) i j hij

end CryptoQUBO
