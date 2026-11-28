module
public import CryptoQUBO.AesCipherFullDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- Both endpoints in an output register have zero cross coefficient,
including the reversed local order of a globally ordered pair. -/
theorem aes_inverse_cipher_local_output_cross_zero {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (u v : Fin 384)
    (hu : 256≤u.val) (hv : 256≤v.val) (hne : u≠v) :
    let c := aesSourceInverseCipherRoundLocalConstraint byte size r
    quadraticCrossCoefficient c.qubo (inputIndex 384 c.auxiliaryCount u)
      (inputIndex 384 c.auxiliaryCount v)=0 := by
  let c := aesSourceInverseCipherRoundLocalConstraint byte size r
  have hz := (aes_source_inverse_cipher_local_key_output_coefficients byte size r).2
  have hne' : u.val≠v.val := fun h => hne (Fin.ext h)
  have hreg : u.val/128=v.val/128 := by have h1:=u.isLt; have h2:=v.isLt; omega
  change quadraticCrossCoefficient c.qubo _ _=0
  unfold quadraticCrossCoefficient
  by_cases huv : (inputIndex 384 c.auxiliaryCount u).val<(inputIndex 384 c.auxiliaryCount v).val
  · rw [ite_eq_left huv]
    exact hz u v (by omega) hreg huv
  · rw [ite_eq_right huv]
    exact hz v u (by omega) hreg.symm (by have ho : ¬u.val<v.val := huv; omega)

/-- Distinct rounds overlap only on the earlier output register, whose
within-register pairs are zero. Thus two nonzero round contributions cannot
share the same logical pair. -/
theorem aes_inverse_cipher_round_nonzero_pair_unique {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (r t : Fin (aesRoundCount size+1)) (i j : Fin (aesCipherLogicalCount size))
    (hij : i.val<j.val)
    (hr : let c := aesSourceInverseCipherRoundConstraint byte size r
      ; c.qubo.pair (inputIndex _ c.auxiliaryCount i) (inputIndex _ c.auxiliaryCount j)≠0)
    (ht : let c := aesSourceInverseCipherRoundConstraint byte size t
      ; c.qubo.pair (inputIndex _ c.auxiliaryCount i) (inputIndex _ c.auxiliaryCount j)≠0) : r=t := by
  by_contra hrt
  obtain ⟨u,v,hu,hv,hne,hcross⟩ := pullback_primary_nonzero_pair_endpoints
    (aesCipherRoundWires size r) (aes_cipher_round_wires_injective size r)
    (aesSourceInverseCipherRoundLocalConstraint byte size r).qubo i j hij hr
  obtain ⟨x,y,hx,hy,hne',hcross'⟩ := pullback_primary_nonzero_pair_endpoints
    (aesCipherRoundWires size t) (aes_cipher_round_wires_injective size t)
    (aesSourceInverseCipherRoundLocalConstraint byte size t).qubo i j hij ht
  have ho := aes_cipher_distinct_round_overlap size r t hrt u x (hu.trans hx.symm)
  have hp := aes_cipher_distinct_round_overlap size r t hrt v y (hv.trans hy.symm)
  rcases ho with ho | ho
  · have huout : 256≤u.val := ho.2.1
    have hvout : 256≤v.val := by rcases hp with hp | hp <;> omega
    exact hcross (aes_inverse_cipher_local_output_cross_zero byte size r u v huout hvout hne)
  · have hxout : 256≤x.val := ho.2.1
    have hyout : 256≤y.val := by rcases hp with hp | hp <;> omega
    exact hcross' (aes_inverse_cipher_local_output_cross_zero byte size t x y hxout hyout hne')

/-- A uniform pair budget for initial, normal and last rounds, before the
logical wire map. No multiplication by the number of rounds is needed later. -/
theorem aes_inverse_cipher_local_all_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hn : ∀ i j, i.val<j.val → ((aesSourceInverseNormalRoundQubo byte).pair i j).natAbs≤441284)
    (hl : ∀ i j, i.val<j.val → ((aesSourceInverseLastRoundQubo byte).pair i j).natAbs≤418180)
    (size : AesKeySize) (r : Fin (aesRoundCount size+1)) :
    let c := aesSourceInverseCipherRoundLocalConstraint byte size r
    ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤441284 := by
  let P (c : CompiledConstraint 384) : Prop := ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤441284
  change P (aesSourceInverseCipherRoundLocalConstraint byte size r)
  by_cases h0 : r.val=0
  · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesInitialAddRoundKeyConstraint := by
      simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_left h0]
    apply (congrArg P hc).mpr
    intro i j _
    exact (aes_add_round_key_coefficient_bounds.2 i j).trans (by decide)
  · by_cases hlast : r.val=aesRoundCount size
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseLastRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_left hlast]
      apply (congrArg P hc).mpr
      intro i j hij
      exact (hl i j hij).trans (by decide)
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseNormalRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_right hlast]
      exact (congrArg P hc).mpr hn

theorem aes_inverse_cipher_round_family_logical_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (hb : ∀ r i j, let c := aesSourceInverseCipherRoundLocalConstraint byte size r
      ; i.val<j.val → (c.qubo.pair i j).natAbs≤441284)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesSourceInverseCipherRoundConstraints byte size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441284 := by
  rw [constraint_family_logical_pair_sum _ _ _ hij]
  simp only [aesSourceInverseCipherRoundConstraints,List.map_ofFn,Function.comp_def]
  let ls := List.finRange (aesRoundCount size+1)
  have hn : (ls.map Fin.val).Nodup :=
    (List.nodup_finRange _).map (fun u v h => Fin.ext h)
  have h := nodup_nonzero_index_sum_bound ls Fin.val hn
    (fun r => (aesSourceInverseCipherRoundConstraint byte size r).qubo.pair
      (inputIndex _ _ i) (inputIndex _ _ j)) 441284
    (fun r _ => pullback_primary_logical_pair_bound (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesSourceInverseCipherRoundLocalConstraint byte size r).qubo 441284 (hb r) i j hij)
    (fun r _ t _ hr ht => congrArg Fin.val
      (aes_inverse_cipher_round_nonzero_pair_unique byte size r t i j hij hr ht))
  simpa only [ls,←List.ofFn_eq_map] using h

/-- Actual selected-generator bound, with every local premise discharged,
for all three AES key sizes and all logical pair locations. -/
theorem inverse34_selected_round_family_logical_pair_bound (size : AesKeySize)
    (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441284 :=
  aes_inverse_cipher_round_family_logical_pair_bound optimizedInverse34SelectedByteCertificate size
    (aes_inverse_cipher_local_all_pair_bound optimizedInverse34SelectedByteCertificate
      inverse34_selected_round_pair_bounds.1 inverse34_selected_round_pair_bounds.2 size) i j hij
end CryptoQUBO
