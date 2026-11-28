module
public import CryptoQUBO.CurrentIlpPackedPairPositions
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpPackedOffsetNormalize (n m : Nat) (coeffs : List Int) : List Int :=
  let d := (n+m)*(n+m+1)/2
  if coeffs.take d=List.replicate d 0 then
    coeffs.take d++[Int.sign ((coeffs[d]?).getD 0)] else coeffs

theorem current_ilp_dot_zero_prefix (pre : List Int) (c : Int) :
    ilpPackedDot (List.replicate pre.length 0++[c]) (pre++[1])=c := by
  induction pre with
  | nil => simp [ilpPackedDot]
  | cons a rest ih =>
    simpa [ilpPackedDot,List.replicate_succ] using ih

theorem current_ilp_offset_vector_energy (n m : Nat) (c : Int)
    (u : Assignment n) (z : Assignment m) :
    ilpPackedDot (List.replicate ((n+m)*(n+m+1)/2) 0++[c])
      ((ilpPackedSlots n m).map (ilpPackedFeature u z))=c := by
  let d := (n+m)*(n+m+1)/2
  let row := (ilpPackedSlots n m).map (ilpPackedFeature u z)
  have ht : row.drop d=[1] := by
    simp [row,d,←List.map_drop,current_ilp_packed_offset_tail,ilpPackedFeature]
  have hl : (row.take d).length=d := by
    simp [row,List.length_take,current_ilp_packed_source_dimension,d]
  have hs : row.take d++[1]=row := by
    rw [←ht,List.take_append_drop]
  have h := current_ilp_dot_zero_prefix (row.take d) c
  rw [hl,hs] at h
  exact h

theorem current_ilp_offset_sign_rows (n m : Nat) (c : Int) (codes : Fin m → Nat)
    (f : Assignment n → Bool)
    (hr : IlpPackedVectorRows (List.replicate ((n+m)*(n+m+1)/2) 0++[c]) codes f) :
    IlpPackedVectorRows (List.replicate ((n+m)*(n+m+1)/2) 0++[Int.sign c]) codes f := by
  simp only [IlpPackedVectorRows,current_ilp_packed_neg,current_ilp_offset_vector_energy] at hr ⊢
  intro u
  have h := hr u
  cases hf : f u with
  | false =>
    have hc : 1≤c := by simpa [hf,olderSynthesisViolation,bit] using h.1
    have hs := Int.sign_eq_one_of_pos (show 0<c by omega)
    simp [hf,olderSynthesisViolation,hs,bit]
  | true =>
    have hc : c=0 := by simpa [hf] using h.1
    simp [hf,olderSynthesisViolation,hc,bit]

theorem current_ilp_offset_normalize_rows (n m : Nat) (coeffs : List Int)
    (hlen : coeffs.length=(n+m)*(n+m+1)/2+1)
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpPackedVectorRows coeffs codes f) :
    IlpPackedVectorRows (ilpPackedOffsetNormalize n m coeffs) codes f := by
  let d := (n+m)*(n+m+1)/2
  by_cases hz : coeffs.take d=List.replicate d 0
  · have hl : (coeffs.drop d).length=1 := by simp [List.length_drop,hlen,d]
    obtain ⟨c,hc⟩ := List.length_eq_one_iff.mp hl
    have he : coeffs=List.replicate d 0++[c] := by
      rw [←hz,←hc,List.take_append_drop]
    have hi : coeffs[d]?=some c := by
      have h := congrArg (fun xs : List Int => xs[0]?) hc
      simpa using h
    have hn : ilpPackedOffsetNormalize n m coeffs=List.replicate d 0++[Int.sign c] := by
      unfold ilpPackedOffsetNormalize
      change (if coeffs.take d=List.replicate d 0 then
        coeffs.take d++[Int.sign ((coeffs[d]?).getD 0)] else coeffs)=_
      simp [hz,hi]
    rw [hn]
    apply current_ilp_offset_sign_rows
    rwa [←he]
  · have hn : ilpPackedOffsetNormalize n m coeffs=coeffs := by
      unfold ilpPackedOffsetNormalize
      change (if coeffs.take d=List.replicate d 0 then
        coeffs.take d++[Int.sign ((coeffs[d]?).getD 0)] else coeffs)=coeffs
      rw [ite_eq_right hz]
    rwa [hn]

theorem current_ilp_offset_normalize_length (n m : Nat) (coeffs : List Int)
    (hlen : coeffs.length=(n+m)*(n+m+1)/2+1) :
    (ilpPackedOffsetNormalize n m coeffs).length=coeffs.length := by
  simp only [ilpPackedOffsetNormalize]
  split
  · simp [List.length_take,hlen]
  · rfl

end CryptoQUBO
