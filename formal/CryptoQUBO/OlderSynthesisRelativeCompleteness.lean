module
public import CryptoQUBO.OlderSynthesisAlternatives
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The substitution functions are searched, rather than prescribed.  This
    converse retains every alternative row and also covers zero dimensions. -/
theorem older_synthesis_complete_rows_exist_iff {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool) :
    (∃ g : Fin m → Assignment n → Bool, olderSynthesisCompleteRows q f g) ↔
      Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x = true) := by
  classical
  constructor
  · rintro ⟨g, hg⟩
    exact older_synthesis_complete_rows_encode q f g hg
  · intro h
    have hw : ∀ x : Assignment n, ∃ s : Assignment m,
        f x = true → q.eval (olderSynthesisJoin x s) = 0 := by
      intro x
      by_cases hx : f x = true
      · obtain ⟨s, hs⟩ := (h.zero_iff x).mpr hx
        exact ⟨s, fun _ => hs⟩
      · exact ⟨fun _ => false, fun ht => False.elim (hx ht)⟩
    choose a ha using hw
    refine ⟨fun i x => a x i, ?_⟩
    apply (older_synthesis_complete_rows_components q f _).mpr
    constructor
    · intro x hx
      exact ha x hx
    · intro x s
      have hn := h.nonnegative x s
      cases hx : f x with
      | false =>
        have hz : q.eval (olderSynthesisJoin x s) ≠ 0 := by
          intro hs
          have ht := (h.zero_iff x).mp ⟨s, hs⟩
          simp [hx] at ht
        have hp : 1 ≤ q.eval (olderSynthesisJoin x s) := by omega
        simpa [olderSynthesisViolation, bit, hx] using hp
      | true => simpa [olderSynthesisViolation, bit, hx] using hn

/-- Relative completeness retains the entire supplied coefficient domain;
    it makes no inference about candidates outside that domain. -/
theorem older_synthesis_bounded_rows_feasible_iff {n m : Nat}
    (within : Quadratic (n + m) → Prop) (f : Assignment n → Bool) :
    (∃ q, within q ∧ ∃ g : Fin m → Assignment n → Bool,
      olderSynthesisCompleteRows q f g) ↔
    ∃ q, within q ∧ Encodes (fun x s => q.eval (olderSynthesisJoin x s))
      (fun x => f x = true) := by
  constructor
  · rintro ⟨q, hq, hg⟩
    exact ⟨q, hq, (older_synthesis_complete_rows_exist_iff q f).mp hg⟩
  · rintro ⟨q, hq, he⟩
    exact ⟨q, hq, (older_synthesis_complete_rows_exist_iff q f).mpr he⟩

end CryptoQUBO
