module
public import CryptoQUBO.CurrentIlpFunctionJointWitness
public import CryptoQUBO.OlderSynthesisFeatures
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def IlpFixedCodeRows {n m : Nat} (q : Quadratic (n+m)) (codes : Fin m → Nat)
    (f : Assignment n → Bool) : Prop :=
  ∀ u,(if f u then q.eval (olderSynthesisJoin u (ilpFunctionBits codes u))=0
      else 1≤q.eval (olderSynthesisJoin u (ilpFunctionBits codes u))) ∧
    ∀ bad : Assignment m,(∃ j,bad j=true) →
      (if f u then 0 else 1)≤q.eval (olderSynthesisJoin u
        (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j)))

theorem current_ilp_fixed_code_flips {m : Nat} (code z : Assignment m) :
    (fun j => Bool.xor (code j) (Bool.xor (code j) (z j)))=z := by
  funext j
  cases code j <;> cases z j <;> rfl

theorem current_ilp_fixed_code_zero_flip {m : Nat} (code z : Assignment m)
    (h : ¬∃ j,Bool.xor (code j) (z j)=true) : z=code := by
  funext j
  have hj : Bool.xor (code j) (z j)=false := by
    cases he : Bool.xor (code j) (z j) with
    | false => rfl
    | true => exact False.elim (h ⟨j,he⟩)
  cases hc : code j <;> cases hz : z j <;> simp_all

theorem current_ilp_fixed_code_rows_lower {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpFixedCodeRows q codes f) (u : Assignment n) (z : Assignment m) :
    (if f u then 0 else 1)≤q.eval (olderSynthesisJoin u z) := by
  obtain ⟨hdesignated,hbad⟩ := hr u
  by_cases hb : ∃ j,Bool.xor (ilpFunctionBits codes u j) (z j)=true
  · have hh := hbad (fun j => Bool.xor (ilpFunctionBits codes u j) (z j)) hb
    rw [current_ilp_fixed_code_flips] at hh
    cases hf : f u <;> simp_all
  · have he := current_ilp_fixed_code_zero_flip (ilpFunctionBits codes u) z hb
    rw [he]
    cases hf : f u <;> simp_all

theorem current_ilp_fixed_code_rows_provider {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpFixedCodeRows q codes f) :
    IlpFunctionProvider q codes (fun u => f u=true) := by
  refine ⟨?_,?_,?_⟩
  · intro u z
    have h := current_ilp_fixed_code_rows_lower q codes f hr u z
    cases hf : f u <;> simp_all
    all_goals omega
  · intro u z hz
    have h := current_ilp_fixed_code_rows_lower q codes f hr u z
    cases hf : f u with
    | true => rfl
    | false => simp only [hf,Bool.false_eq_true,↓reduceIte,hz] at h; omega
  · intro u hf
    simpa only [hf,↓reduceIte] using (hr u).1

/-- The default Boolean fixed-code row contract is exactly the provider contract.
No uniqueness of the designated auxiliary code is required on satisfying inputs. -/
theorem current_ilp_fixed_code_rows_iff_provider {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool) :
    IlpFixedCodeRows q codes f ↔ IlpFunctionProvider q codes (fun u => f u=true) := by
  constructor
  · exact current_ilp_fixed_code_rows_provider q codes f
  · intro hp u
    have hl : ∀ z, (if f u then 0 else 1)≤q.eval (olderSynthesisJoin u z) := by
      intro z
      have hn := hp.1 u z
      cases hf : f u with
      | true => simpa [hf] using hn
      | false =>
        have hz : q.eval (olderSynthesisJoin u z)≠0 := by
          intro he
          have ht := hp.2.1 u z he
          simp [hf] at ht
        simp only [Bool.false_eq_true, ↓reduceIte]
        omega
    constructor
    · cases hf : f u with
      | true => simpa [hf] using hp.2.2 u hf
      | false => simpa [hf] using hl (ilpFunctionBits codes u)
    · intro bad _
      exact hl _

/-- Signed rows use exactly the builder's -feature <= -violation convention.
All function values are Boolean; don't-care and nondefault coeff/known-sub options
are outside this default-row contract. -/
def IlpFixedSignedRows {n m : Nat} (q : Quadratic (n+m)) (codes : Fin m → Nat)
    (f : Assignment n → Bool) : Prop :=
  ∀ u, (if f u then
      olderSynthesisFeatureDot q u (ilpFunctionBits codes u)=0
    else -olderSynthesisFeatureDot q u (ilpFunctionBits codes u)≤ -olderSynthesisViolation f u) ∧
    ∀ bad : Assignment m, (∃ j,bad j=true) →
      -olderSynthesisFeatureDot q u
        (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j))≤ -olderSynthesisViolation f u

theorem current_ilp_fixed_signed_rows_iff {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool) :
    IlpFixedSignedRows q codes f ↔ IlpFixedCodeRows q codes f := by
  unfold IlpFixedSignedRows IlpFixedCodeRows
  simp_rw [older_synthesis_feature_dot_eval]
  have hv : ∀ u, olderSynthesisViolation f u=(if f u then 0 else 1) := by
    intro u
    cases hf : f u <;> simp [olderSynthesisViolation, bit, hf]
  simp_rw [hv, neg_le_neg_iff]
  apply forall_congr'
  intro u
  cases f u <;> simp

theorem current_ilp_fixed_signed_rows_provider {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpFixedSignedRows q codes f) :
    IlpFunctionProvider q codes (fun u => f u=true) :=
  current_ilp_fixed_code_rows_provider q codes f
    ((current_ilp_fixed_signed_rows_iff q codes f).mp hr)

end CryptoQUBO
