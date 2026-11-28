module
public import CryptoQUBO.OlderSynthesisFeatures
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def olderSynthesisAlternativeRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  ∀ x mask, mask ≠ (fun _ => false) →
    -olderSynthesisFeatureDot q x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x)) ≤
      -olderSynthesisViolation f x

def olderSynthesisCompleteRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  olderSynthesisPrescribedRows q f g ∧ olderSynthesisAlternativeRows q f g

def olderSynthesisStrictAlternativeRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  ∀ x mask, mask ≠ (fun _ => false) →
    -olderSynthesisFeatureDot q x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x)) ≤
      if olderSynthesisViolation f x = 0 then -olderSynthesisViolation f x - 1
        else -olderSynthesisViolation f x

theorem older_synthesis_nonzero_mask_iff {m : Nat} (mask chosen : Assignment m) :
    mask ≠ (fun _ => false) ↔ olderSynthesisMaskFlip mask chosen ≠ chosen := by
  constructor
  · intro hm he
    exact hm ((older_synthesis_mask_unchanged_iff mask chosen).mp he)
  · intro he hm
    exact he ((older_synthesis_mask_unchanged_iff mask chosen).mpr hm)

theorem older_synthesis_nonzero_mask_card (m : Nat) :
    Fintype.card {mask : Assignment m // mask ≠ (fun _ => false)} = 2 ^ m - 1 := by
  classical
  rw [Fintype.card_subtype_compl (fun mask : Assignment m => mask = (fun _ => false)),
    older_synthesis_auxiliary_assignment_card]
  simp

theorem older_synthesis_alternative_row_count (n m : Nat) :
    Fintype.card (Assignment n × {mask : Assignment m // mask ≠ (fun _ => false)}) =
      2 ^ n * (2 ^ m - 1) := by
  simp

theorem older_synthesis_alternative_rows_components {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) :
    olderSynthesisAlternativeRows q f g ↔
      ∀ x s, s ≠ olderSynthesisChosen g x →
        olderSynthesisViolation f x ≤ q.eval (olderSynthesisJoin x s) := by
  constructor
  · intro h x s hs
    obtain ⟨mask, he⟩ := older_synthesis_mask_surjective (olderSynthesisChosen g x) s
    have hn : mask ≠ (fun _ => false) :=
      (older_synthesis_nonzero_mask_iff mask (olderSynthesisChosen g x)).mpr (by
        rw [he]
        exact hs)
    have hr := h x mask hn
    rw [older_synthesis_signed_feature_row, he] at hr
    exact hr
  · intro h x mask hm
    rw [older_synthesis_signed_feature_row]
    exact h x _ ((older_synthesis_nonzero_mask_iff mask (olderSynthesisChosen g x)).mp hm)

theorem older_synthesis_complete_rows_components {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) :
    olderSynthesisCompleteRows q f g ↔
      (∀ x, f x = true → q.eval (olderSynthesisJoin x (olderSynthesisChosen g x)) = 0) ∧
      (∀ x s, olderSynthesisViolation f x ≤ q.eval (olderSynthesisJoin x s)) := by
  constructor
  · rintro ⟨hp, ha⟩
    obtain ⟨hg, hb⟩ := (older_synthesis_prescribed_rows_components q f g).mp hp
    refine ⟨hg, ?_⟩
    intro x s
    by_cases hs : s = olderSynthesisChosen g x
    · subst s
      cases hx : f x
      · simpa [olderSynthesisViolation, bit, hx] using hb x hx
      · simp [olderSynthesisViolation, bit, hx, hg x hx]
    · exact (older_synthesis_alternative_rows_components q f g).mp ha x s hs
  · rintro ⟨hg, hl⟩
    constructor
    · apply (older_synthesis_prescribed_rows_components q f g).mpr
      refine ⟨hg, ?_⟩
      intro x hx
      simpa [olderSynthesisViolation, bit, hx] using hl x (olderSynthesisChosen g x)
    · exact (older_synthesis_alternative_rows_components q f g).mpr (fun x s _ => hl x s)

theorem older_synthesis_complete_rows_encode {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) (h : olderSynthesisCompleteRows q f g) :
    Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x = true) := by
  obtain ⟨hg, hl⟩ := (older_synthesis_complete_rows_components q f g).mp h
  apply older_synthesis_prescribed_rows_encode _ _ (olderSynthesisChosen g) hg
  intro x s _
  cases hx : f x <;> simpa [olderSynthesisViolation, bit, hx] using hl x s

theorem older_synthesis_join_split {n m : Nat} (y : Assignment (n + m)) :
    olderSynthesisJoin (fun i : Fin n => y (i.castAdd m))
      (fun j : Fin m => y (j.natAdd n)) = y := by
  funext i
  refine Fin.addCases ?_ ?_ i
  · intro j
    simp [olderSynthesisJoin]
  · intro j
    simp [olderSynthesisJoin]

theorem older_synthesis_complete_rows_global_nonnegative {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) (h : olderSynthesisCompleteRows q f g) :
    ∀ y : Assignment (n + m), 0 ≤ q.eval y := by
  intro y
  rw [← older_synthesis_join_split y]
  exact (older_synthesis_complete_rows_encode q f g h).nonnegative _ _

theorem older_synthesis_strict_violation_rhs {n : Nat}
    (f : Assignment n → Bool) (x : Assignment n) :
    (if olderSynthesisViolation f x = 0 then -olderSynthesisViolation f x - 1
      else -olderSynthesisViolation f x) = -1 := by
  cases hx : f x <;> simp [olderSynthesisViolation, bit, hx]

theorem older_synthesis_strict_alternative_rows_components {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) :
    olderSynthesisStrictAlternativeRows q f g ↔
      ∀ x s, s ≠ olderSynthesisChosen g x → 1 ≤ q.eval (olderSynthesisJoin x s) := by
  constructor
  · intro h x s hs
    obtain ⟨mask, he⟩ := older_synthesis_mask_surjective (olderSynthesisChosen g x) s
    have hn : mask ≠ (fun _ => false) :=
      (older_synthesis_nonzero_mask_iff mask (olderSynthesisChosen g x)).mpr (by
        rw [he]
        exact hs)
    have hr := h x mask hn
    rw [older_synthesis_strict_violation_rhs, older_synthesis_feature_dot_eval, he] at hr
    omega
  · intro h x mask hm
    rw [older_synthesis_strict_violation_rhs, older_synthesis_feature_dot_eval]
    have hr := h x _ ((older_synthesis_nonzero_mask_iff mask (olderSynthesisChosen g x)).mp hm)
    omega

theorem older_synthesis_strict_rows_imply_complete {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool)
    (hp : olderSynthesisPrescribedRows q f g)
    (hs : olderSynthesisStrictAlternativeRows q f g) :
    olderSynthesisCompleteRows q f g := by
  refine ⟨hp, (older_synthesis_alternative_rows_components q f g).mpr ?_⟩
  intro x s hn
  have he := (older_synthesis_strict_alternative_rows_components q f g).mp hs x s hn
  have hv := older_synthesis_violation_values f x
  omega

theorem older_synthesis_parsimonious_unique_zero {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool)
    (hp : olderSynthesisPrescribedRows q f g)
    (hs : olderSynthesisStrictAlternativeRows q f g) :
    ∀ x s, q.eval (olderSynthesisJoin x s) = 0 ↔
      f x = true ∧ s = olderSynthesisChosen g x := by
  obtain ⟨hg, hb⟩ := (older_synthesis_prescribed_rows_components q f g).mp hp
  apply older_synthesis_parsimonious_rows_exact _ _ (olderSynthesisChosen g) hg
  intro x s h
  by_cases hn : s = olderSynthesisChosen g x
  · subst s
    have hx : f x = false := by
      cases he : f x
      · rfl
      · rcases h with hf | hf
        · exact False.elim (hf he)
        · exact False.elim (hf rfl)
    exact hb x hx
  · exact (older_synthesis_strict_alternative_rows_components q f g).mp hs x s hn

theorem older_synthesis_parsimonious_one_witness {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool)
    (hp : olderSynthesisPrescribedRows q f g)
    (hs : olderSynthesisStrictAlternativeRows q f g) (x : Assignment n) :
    (∃! s : Assignment m, q.eval (olderSynthesisJoin x s) = 0) ↔ f x = true := by
  have hz := older_synthesis_parsimonious_unique_zero q f g hp hs x
  constructor
  · rintro ⟨s, he, _⟩
    exact (hz s).mp he |>.1
  · intro hx
    refine ⟨olderSynthesisChosen g x, (hz _).mpr ⟨hx, rfl⟩, ?_⟩
    intro s he
    exact (hz s).mp he |>.2

theorem older_synthesis_parsimonious_global_zero {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool)
    (hp : olderSynthesisPrescribedRows q f g)
    (hs : olderSynthesisStrictAlternativeRows q f g) (y : Assignment (n + m)) :
    q.eval y = 0 ↔
      f (fun i : Fin n => y (i.castAdd m)) = true ∧
      (fun j : Fin m => y (j.natAdd n)) =
        olderSynthesisChosen g (fun i : Fin n => y (i.castAdd m)) := by
  have h := older_synthesis_parsimonious_unique_zero q f g hp hs
    (fun i : Fin n => y (i.castAdd m)) (fun j : Fin m => y (j.natAdd n))
  simpa only [older_synthesis_join_split] using h

theorem older_synthesis_parsimonious_solution_count {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool)
    (hp : olderSynthesisPrescribedRows q f g)
    (hs : olderSynthesisStrictAlternativeRows q f g) :
    Fintype.card {y : Assignment (n + m) // q.eval y = 0} =
      Fintype.card {x : Assignment n // f x = true} := by
  classical
  let project : {y : Assignment (n + m) // q.eval y = 0} →
      {x : Assignment n // f x = true} := fun y =>
    ⟨fun i => y.1 (i.castAdd m),
      ((older_synthesis_parsimonious_global_zero q f g hp hs y.1).mp y.2).1⟩
  apply Fintype.card_of_bijective (f := project)
  constructor
  · intro y z he
    have hprimary : (fun i : Fin n => y.1 (i.castAdd m)) =
        (fun i : Fin n => z.1 (i.castAdd m)) := congrArg Subtype.val he
    have hy := ((older_synthesis_parsimonious_global_zero q f g hp hs y.1).mp y.2).2
    have hz := ((older_synthesis_parsimonious_global_zero q f g hp hs z.1).mp z.2).2
    have haux : (fun j : Fin m => y.1 (j.natAdd n)) =
        (fun j : Fin m => z.1 (j.natAdd n)) :=
      hy.trans ((congrArg (olderSynthesisChosen g) hprimary).trans hz.symm)
    apply Subtype.ext
    funext i
    refine Fin.addCases ?_ ?_ i
    · intro j
      exact congrFun hprimary j
    · intro j
      exact congrFun haux j
  · intro x
    refine ⟨⟨olderSynthesisJoin x.1 (olderSynthesisChosen g x.1),
      (older_synthesis_parsimonious_unique_zero q f g hp hs x.1 _).mpr ⟨x.2, rfl⟩⟩, ?_⟩
    apply Subtype.ext
    funext i
    simp [project, olderSynthesisJoin]

end CryptoQUBO
