module
public import CryptoQUBO.CurrentIlpPackedLayout
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpPackedTerm {n m : Nat} (c : Int) : IlpPackedSlot n m → QTerm (n+m)
  | .inputLinear i => .linear c (i.castAdd m)
  | .inputPair i j => .product c (i.castAdd m) (j.castAdd m)
  | .cross j i => .product c (i.castAdd m) (j.natAdd n)
  | .auxLinear j => .linear c (j.natAdd n)
  | .auxPair i j => .product c (i.natAdd n) (j.natAdd n)
  | .offset => .constant c

def ilpPackedExtract (n m : Nat) (coeffs : List Int) : Quadratic (n+m) :=
  termsCompile (List.zipWith ilpPackedTerm coeffs (ilpPackedSlots n m))

theorem current_ilp_packed_term_value {n m : Nat} (c : Int) (slot : IlpPackedSlot n m)
    (u : Assignment n) (z : Assignment m) :
    termEval (olderSynthesisJoin u z) (ilpPackedTerm c slot)=c*ilpPackedFeature u z slot := by
  cases slot <;> simp [ilpPackedTerm,termEval,ilpPackedFeature,olderSynthesisJoin,mul_assoc]

theorem current_ilp_packed_vector_terms {n m : Nat} (coeffs : List Int)
    (slots : List (IlpPackedSlot n m)) (u : Assignment n) (z : Assignment m) :
    termsEval (List.zipWith ilpPackedTerm coeffs slots) (olderSynthesisJoin u z)=
      ilpPackedDot coeffs (slots.map (ilpPackedFeature u z)) := by
  induction coeffs generalizing slots with
  | nil => simp [termsEval,ilpPackedDot]
  | cons c rest ih =>
    cases slots with
    | nil => simp [termsEval,ilpPackedDot]
    | cons slot tail =>
      simpa [termsEval,ilpPackedDot,current_ilp_packed_term_value] using
        congrArg (fun v => c*ilpPackedFeature u z slot+v) (ih tail)

/-- Actual vector extraction; no supplied-q correspondence premise. -/
theorem current_ilp_packed_extract_energy (n m : Nat) (coeffs : List Int)
    (u : Assignment n) (z : Assignment m) :
    (ilpPackedExtract n m coeffs).eval (olderSynthesisJoin u z)=
      ilpPackedDot coeffs ((ilpPackedSlots n m).map (ilpPackedFeature u z)) := by
  unfold ilpPackedExtract
  rw [termsCompile_correct,current_ilp_packed_vector_terms]

def IlpPackedVectorRows {n m : Nat} (coeffs : List Int) (codes : Fin m → Nat)
    (f : Assignment n → Bool) : Prop :=
  let row := fun u z => (ilpPackedSlots n m).map (ilpPackedFeature u z)
  ∀ u,(if f u then ilpPackedDot coeffs (row u (ilpFunctionBits codes u))=0
    else ilpPackedDot coeffs ((row u (ilpFunctionBits codes u)).map Neg.neg)≤ -olderSynthesisViolation f u) ∧
    ∀ bad : Assignment m,(∃ j,bad j=true) →
      ilpPackedDot coeffs
        ((row u (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j))).map Neg.neg)≤ -olderSynthesisViolation f u

theorem current_ilp_packed_vector_rows_extract {n m : Nat} (coeffs : List Int)
    (codes : Fin m → Nat) (f : Assignment n → Bool) :
    IlpPackedVectorRows coeffs codes f ↔
      IlpFixedSignedRows (ilpPackedExtract n m coeffs) codes f := by
  unfold IlpPackedVectorRows IlpFixedSignedRows
  simp only [older_synthesis_feature_dot_eval,current_ilp_packed_extract_energy,current_ilp_packed_neg]

theorem current_ilp_packed_vector_provider {n m : Nat} (coeffs : List Int)
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpPackedVectorRows coeffs codes f) :
    IlpFunctionProvider (ilpPackedExtract n m coeffs) codes (fun u => f u=true) :=
  current_ilp_fixed_signed_rows_provider _ codes f
    ((current_ilp_packed_vector_rows_extract coeffs codes f).mp hr)

theorem current_ilp_packed_vector_dimensions {n m : Nat} (coeffs : List Int)
    (h : coeffs.length=(n+m)*(n+m+1)/2+1) (u : Assignment n) (z : Assignment m) :
    ((ilpPackedSlots n m).map (ilpPackedFeature u z)).length=coeffs.length := by
  rw [List.length_map,current_ilp_packed_source_dimension,h]

end CryptoQUBO
