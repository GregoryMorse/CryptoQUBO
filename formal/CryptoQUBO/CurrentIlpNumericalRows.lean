module
public import CryptoQUBO.CurrentIlpRationalResidual
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def IlpPackedRationalRows {n m : Nat} (raw : List Rat) (codes : Fin m → Nat)
    (f : Assignment n → Bool) (tol : Rat) : Prop :=
  let row := fun u z => (ilpPackedSlots n m).map (ilpPackedFeature u z)
  ∀ u,(if f u then |ilpPackedRatDot raw (row u (ilpFunctionBits codes u))|≤tol
    else ilpPackedRatDot raw ((row u (ilpFunctionBits codes u)).map Neg.neg)≤
      ((-olderSynthesisViolation f u : Int):Rat)+tol) ∧
    ∀ bad : Assignment m,(∃ j,bad j=true) →
      ilpPackedRatDot raw
        ((row u (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j))).map Neg.neg)≤
          ((-olderSynthesisViolation f u : Int):Rat)+tol

theorem current_ilp_packed_feature_abs {n m : Nat} (u : Assignment n) (z : Assignment m)
    (slot : IlpPackedSlot n m) : |((ilpPackedFeature u z slot:Int):Rat)|≤1 := by
  cases slot with
  | inputLinear i => cases h : u i <;> norm_num [ilpPackedFeature,bit,h]
  | inputPair i j => cases hi : u i <;> cases hj : u j <;> norm_num [ilpPackedFeature,bit,hi,hj]
  | cross j i => cases hi : u i <;> cases hj : z j <;> norm_num [ilpPackedFeature,bit,hi,hj]
  | auxLinear j => cases h : z j <;> norm_num [ilpPackedFeature,bit,h]
  | auxPair i j => cases hi : z i <;> cases hj : z j <;> norm_num [ilpPackedFeature,bit,hi,hj]
  | offset => norm_num [ilpPackedFeature]

theorem current_ilp_numerical_rows_exact {n m : Nat} (rounded : List Int) (raw : List Rat)
    (codes : Fin m → Nat) (f : Assignment n → Bool) (tol : Rat)
    (hlen : raw.length=rounded.length) (hs : IlpPackedRationalRows raw codes f tol)
    (hbudget : tol+ilpPackedRoundL1 rounded raw<1) : IlpPackedVectorRows rounded codes f := by
  have hbound (u : Assignment n) (z : Assignment m) :
      ∀ a∈(ilpPackedSlots n m).map (ilpPackedFeature u z),|(a:Rat)|≤1 := by
    intro a ha
    obtain ⟨slot,_,rfl⟩ := List.mem_map.mp ha
    exact current_ilp_packed_feature_abs u z slot
  have hneg (u : Assignment n) (z : Assignment m) :
      ∀ a∈((ilpPackedSlots n m).map (ilpPackedFeature u z)).map Neg.neg,|(a:Rat)|≤1 := by
    intro a ha
    obtain ⟨v,hv,rfl⟩ := List.mem_map.mp ha
    simpa using hbound u z v hv
  simp only [IlpPackedRationalRows] at hs
  simp only [IlpPackedVectorRows]
  intro u
  have h := hs u
  constructor
  · cases hf : f u with
    | false =>
      apply current_ilp_integer_le_of_residual _ _
        (ilpPackedRatDot raw (((ilpPackedSlots n m).map
          (ilpPackedFeature u (ilpFunctionBits codes u))).map Neg.neg)) tol
        (ilpPackedRoundL1 rounded raw)
      · simpa [hf] using h.1
      · exact current_ilp_round_dot_error rounded raw _ hlen (hneg u _)
      · exact hbudget
    | true =>
      apply current_ilp_integer_eq_of_residual _ 0
        (ilpPackedRatDot raw ((ilpPackedSlots n m).map
          (ilpPackedFeature u (ilpFunctionBits codes u)))) tol (ilpPackedRoundL1 rounded raw)
      · simpa [hf] using h.1
      · exact current_ilp_round_dot_error rounded raw _ hlen (hbound u _)
      · exact hbudget
  · intro bad hb
    apply current_ilp_integer_le_of_residual _ _
      (ilpPackedRatDot raw (((ilpPackedSlots n m).map
        (ilpPackedFeature u (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j)))).map Neg.neg))
      tol (ilpPackedRoundL1 rounded raw)
    · exact h.2 bad hb
    · exact current_ilp_round_dot_error rounded raw _ hlen (hneg u _)
    · exact hbudget

theorem current_ilp_numerical_postprocess_certificate (n m : Nat)
    (rounded : List Int) (raw : List Rat) (codes : Fin m → Nat)
    (f : Assignment n → Bool) (tol : Rat)
    (hdim : rounded.length=(n+m)*(n+m+1)/2+1)
    (hlen : raw.length=rounded.length) (hs : IlpPackedRationalRows raw codes f tol)
    (hbudget : tol+ilpPackedRoundL1 rounded raw<1) :
    (ilpPackedOffsetNormalize n m rounded).length=(n+m)*(n+m+1)/2+1 ∧
      IlpPackedVectorRows (ilpPackedOffsetNormalize n m rounded) codes f :=
  current_ilp_postprocess_certificate n m rounded codes f
    ⟨hdim,current_ilp_numerical_rows_exact rounded raw codes f tol hlen hs hbudget⟩

theorem current_ilp_numerical_postprocess_provider (n m : Nat)
    (rounded : List Int) (raw : List Rat) (codes : Fin m → Nat)
    (f : Assignment n → Bool) (tol : Rat)
    (hdim : rounded.length=(n+m)*(n+m+1)/2+1)
    (hlen : raw.length=rounded.length) (hs : IlpPackedRationalRows raw codes f tol)
    (hbudget : tol+ilpPackedRoundL1 rounded raw<1) :
    IlpFunctionProvider (ilpPackedExtract n m (ilpPackedOffsetNormalize n m rounded)) codes
      (fun u => f u=true) :=
  current_ilp_packed_vector_provider _ codes f
    (current_ilp_numerical_postprocess_certificate n m rounded raw codes f tol hdim hlen hs hbudget).2

end CryptoQUBO
