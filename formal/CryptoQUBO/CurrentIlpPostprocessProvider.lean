module
public import CryptoQUBO.CurrentIlpOffsetNormalize
public import CryptoQUBO.CurrentCnfFormmapVectorReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_noaux_vector_rows_iff (n : Nat) (coeffs : List Int)
    (f : Assignment n → Bool) :
    IlpPackedVectorRows coeffs (fun j : Fin 0 => Fin.elim0 j) f ↔
      ∀ u,if f u then
        ilpPackedDot coeffs ((ilpPackedSlots n 0).map (ilpPackedFeature u (fun j => Fin.elim0 j)))=0
      else 1≤ilpPackedDot coeffs
        ((ilpPackedSlots n 0).map (ilpPackedFeature u (fun j => Fin.elim0 j))) := by
  have hb (u : Assignment n) : ilpFunctionBits (fun j : Fin 0 => Fin.elim0 j) u=
      (fun j : Fin 0 => Fin.elim0 j) := by funext j; exact Fin.elim0 j
  simp only [IlpPackedVectorRows,hb,current_ilp_packed_neg]
  constructor
  · intro h u
    have hd := (h u).1
    cases hf : f u <;> simpa [hf,olderSynthesisViolation,bit] using hd
  · intro h u
    constructor
    · have hd := h u
      cases hf : f u <;> simpa [hf,olderSynthesisViolation,bit] using hd
    · intro bad hex
      obtain ⟨j,_⟩ := hex
      exact Fin.elim0 j

theorem current_ilp_postprocess_certificate (n m : Nat) (coeffs : List Int)
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hc : coeffs.length=(n+m)*(n+m+1)/2+1 ∧ IlpPackedVectorRows coeffs codes f) :
    (ilpPackedOffsetNormalize n m coeffs).length=(n+m)*(n+m+1)/2+1 ∧
      IlpPackedVectorRows (ilpPackedOffsetNormalize n m coeffs) codes f := by
  exact ⟨(current_ilp_offset_normalize_length n m coeffs hc.1).trans hc.1,
    current_ilp_offset_normalize_rows n m coeffs hc.1 codes f hc.2⟩

theorem current_cnf_formmap_postprocess_cache_provider (group : List (List Int))
    (m : Nat) (codes : Fin m → Nat) (coeffs : List Int)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hc : let n := (cnfFormmapGroupOrder group).length
      coeffs.length=(n+m)*(n+m+1)/2+1 ∧ IlpPackedVectorRows coeffs codes cached) :
    IlpFunctionProvider
      (ilpPackedExtract (cnfFormmapGroupOrder group).length m
        (ilpPackedOffsetNormalize (cnfFormmapGroupOrder group).length m coeffs)) codes
      (fun u => cnfFormmapSortedFunction group u=true) := by
  exact current_cnf_formmap_cache_provider _ codes cached _ hk
    (current_ilp_packed_vector_provider _ codes cached
      (current_ilp_postprocess_certificate _ m coeffs codes cached hc).2)

theorem current_ilp_noaux_postprocess_provider (n : Nat) (coeffs : List Int)
    (f : Assignment n → Bool) (hlen : coeffs.length=n*(n+1)/2+1)
    (hrows : ∀ u,if f u then
      ilpPackedDot coeffs ((ilpPackedSlots n 0).map (ilpPackedFeature u (fun j => Fin.elim0 j)))=0
      else 1≤ilpPackedDot coeffs
        ((ilpPackedSlots n 0).map (ilpPackedFeature u (fun j => Fin.elim0 j)))) :
    IlpFunctionProvider (ilpPackedExtract n 0 (ilpPackedOffsetNormalize n 0 coeffs))
      (fun j : Fin 0 => Fin.elim0 j) (fun u => f u=true) := by
  apply current_ilp_packed_vector_provider
  apply current_ilp_offset_normalize_rows n 0 coeffs (by simpa using hlen)
  exact (current_ilp_noaux_vector_rows_iff n coeffs f).mpr hrows

theorem current_ilp_solver_slice_length {α : Type} (n m : Nat) (xs : List α)
    (round : α → Int) (hlen : (n+m)*(n+m+1)/2+1≤xs.length) :
    ((xs.take ((n+m)*(n+m+1)/2+1)).map round).length=(n+m)*(n+m+1)/2+1 := by
  simp [List.length_take,Nat.min_eq_left hlen]

end CryptoQUBO
