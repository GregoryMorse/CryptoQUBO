module
public import CryptoQUBO.CurrentIlpPostprocessProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpFixedReturnCheck {n m : Nat} (coeffs : List Int) (codes : Fin m → Nat)
    (f : Assignment n → Bool) : Bool := by
  exact @decide (coeffs.length=(n+m)*(n+m+1)/2+1 ∧ IlpPackedVectorRows coeffs codes f)
    (by unfold IlpPackedVectorRows; infer_instance)

theorem current_ilp_fixed_return_check_exact {n m : Nat} (coeffs : List Int)
    (codes : Fin m → Nat) (f : Assignment n → Bool) :
    ilpFixedReturnCheck coeffs codes f=true ↔
      coeffs.length=(n+m)*(n+m+1)/2+1 ∧ IlpPackedVectorRows coeffs codes f := by
  simp only [ilpFixedReturnCheck,decide_eq_true_eq]

theorem current_ilp_fixed_return_checked_provider {n m : Nat} (coeffs : List Int)
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (h : ilpFixedReturnCheck coeffs codes f=true) :
    (ilpPackedOffsetNormalize n m coeffs).length=(n+m)*(n+m+1)/2+1 ∧
      IlpFunctionProvider (ilpPackedExtract n m (ilpPackedOffsetNormalize n m coeffs))
        codes (fun u => f u=true) := by
  have hc := current_ilp_postprocess_certificate n m coeffs codes f
    ((current_ilp_fixed_return_check_exact coeffs codes f).mp h)
  exact ⟨hc.1,current_ilp_packed_vector_provider _ codes f hc.2⟩

end CryptoQUBO
