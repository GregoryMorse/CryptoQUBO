module
public import CryptoQUBO.CurrentILPSourceContracts
public import CryptoQUBO.CurrentCoverParagraph
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Strong functional substitution at every satisfying input, not only one
    arbitrarily designated witness among several possible zero witnesses. -/
def currentSynthesisStrongPattern {X A : Type} (energy : X → A → Int)
    (relation : X → Prop) (witness : X → A) : Prop :=
  (∀ x, relation x → energy x (witness x) = 0) ∧
  (∀ x a, ¬ (relation x ∧ a = witness x) → 0 < energy x a)

theorem current_synthesis_strong_pattern_iff {X A : Type}
    (energy : X → A → Int) (relation : X → Prop) (witness : X → A) :
    currentSynthesisStrongPattern energy relation witness ↔
      Nonnegative energy ∧ UniqueZeroWitness energy relation witness := by
  classical
  constructor
  · rintro ⟨hz, hp⟩
    constructor
    · intro x a
      by_cases hg : relation x ∧ a = witness x
      · rw [hg.2, hz x hg.1]
      · exact le_of_lt (hp x a hg)
    · intro x a
      constructor
      · intro he
        by_contra hg
        have h := hp x a hg
        omega
      · rintro ⟨hx, ha⟩
        rw [ha]
        exact hz x hx
  · rintro ⟨hn, hu⟩
    constructor
    · intro x hx
      exact (hu x (witness x)).mpr ⟨hx, rfl⟩
    · intro x a hg
      have h := hn x a
      have he : energy x a ≠ 0 := fun he => hg ((hu x a).mp he)
      omega

theorem current_synthesis_strong_pattern_encodes {X A : Type}
    (energy : X → A → Int) (relation : X → Prop) (witness : X → A)
    (h : currentSynthesisStrongPattern energy relation witness) :
    Encodes energy relation := by
  have hs := (current_synthesis_strong_pattern_iff energy relation witness).mp h
  exact uniqueZeroWitness_encodes hs.1 hs.2

theorem current_synthesis_strong_single_min_term_exact {X A : Type}
    (energy : X → A → Int) (xmin : X) (valid : A) :
    currentSynthesisStrongPattern energy (fun x => x = xmin) (fun _ => valid) ↔
      manuscriptSingleMinPattern energy xmin valid := by
  classical
  rw [current_synthesis_strong_pattern_iff, manuscript_single_min_pattern_iff]

theorem current_synthesis_non_min_term_positive {X A : Type}
    (energy : X → A → Int) (relation : X → Prop) (h : Encodes energy relation)
    (x : X) (hx : ¬ relation x) (a : A) : 0 < energy x a := by
  have hn := h.nonnegative x a
  have he : energy x a ≠ 0 := fun he => hx ((h.zero_iff x).mp ⟨a, he⟩)
  omega

/-- An actual corrected min-term selector row can have two zero witnesses. -/
theorem current_synthesis_selector_two_zero_witnesses :
    manuscriptSelectorRow 2 (fun _ => 0) 1 ∧
      ¬ ∃ i : Fin 2, (∀ j : Fin 2, (0 : Int) = 0 → j = i) := by
  constructor
  · apply (manuscript_selector_row_iff 2 (fun _ => 0) 1 (by decide)).mpr
    exact ⟨fun _ => by decide, ⟨0, rfl⟩⟩
  · rintro ⟨i, hi⟩
    have he := (hi 0 rfl).trans (hi 1 rfl).symm
    have h := congrArg Fin.val he
    contradiction

def currentSynthesisUnneededAuxQubo : Quadratic 2 :=
  termsCompile [.constant 1, .linear (-1) 0, .linear 1 1]

def currentSynthesisNoAuxQubo : Quadratic 1 :=
  termsCompile [.constant 1, .linear (-1) 0]

theorem current_synthesis_unneeded_aux_energy (x : Assignment 1) (s : Assignment 1) :
    currentSynthesisUnneededAuxQubo.eval (joinAssignment x s) = 1-bit (x 0)+bit (s 0) := by
  rw [currentSynthesisUnneededAuxQubo, termsCompile_correct]
  simp [termsEval, termEval, joinAssignment]
  omega

theorem current_synthesis_unneeded_aux_strong :
    currentSynthesisStrongPattern
      (fun (x : Assignment 1) (s : Assignment 1) =>
        currentSynthesisUnneededAuxQubo.eval (joinAssignment x s))
      (fun x => x 0 = true) (fun _ _ => false) := by
  constructor
  · intro x hx
    change currentSynthesisUnneededAuxQubo.eval (joinAssignment x (fun (_ : Fin 1) => false)) = 0
    rw [current_synthesis_unneeded_aux_energy]
    simp [hx, bit]
  · intro x s hbad
    change 0 < currentSynthesisUnneededAuxQubo.eval (joinAssignment x s)
    rw [current_synthesis_unneeded_aux_energy]
    have hn : ¬ (x 0 = true ∧ s 0 = false) := by
      rintro ⟨hx, hs⟩
      apply hbad
      refine ⟨hx, ?_⟩
      funext i
      have hi : i = 0 := Subsingleton.elim _ _
      simpa only [hi] using hs
    cases hx : x 0 <;> cases hs : s 0 <;> simp [hx, hs, bit] at *

theorem current_synthesis_no_aux_encodes :
    Encodes
      (fun (x : Assignment 1) (_ : Assignment 0) => currentSynthesisNoAuxQubo.eval x)
      (fun x => x 0 = true) := by
  have he : ∀ x : Assignment 1, currentSynthesisNoAuxQubo.eval x = 1-bit (x 0) := by
    intro x
    rw [currentSynthesisNoAuxQubo, termsCompile_correct]
    simp [termsEval, termEval]
    omega
  refine ⟨?_, ?_⟩
  · intro x _
    change 0 ≤ currentSynthesisNoAuxQubo.eval x
    rw [he x]
    cases x 0 <;> decide
  · intro x
    constructor
    · rintro ⟨_, hx⟩
      rw [he x] at hx
      cases h : x 0 <;> simp [h, bit] at *
    · intro hx
      exact ⟨fun i => Fin.elim0 i, by rw [he x]; simp [hx, bit]⟩

/-- The manuscript's strong unique single-min-term contract does not prove
    that one auxiliary is minimal: a zero-auxiliary encoding also exists. -/
theorem current_synthesis_unique_witness_does_not_certify_auxiliary_optimum :
    currentSynthesisStrongPattern
      (fun (x : Assignment 1) (s : Assignment 1) =>
        currentSynthesisUnneededAuxQubo.eval (joinAssignment x s))
      (fun x => x 0 = true) (fun _ _ => false) ∧
    Encodes
      (fun (x : Assignment 1) (_ : Assignment 0) => currentSynthesisNoAuxQubo.eval x)
      (fun x => x 0 = true) ∧ (0 : Nat) < 1 :=
  ⟨current_synthesis_unneeded_aux_strong, current_synthesis_no_aux_encodes, by decide⟩

/-- Conversely, the source OR10 example has two zero witnesses at population6
    and nevertheless needs three auxiliaries among all real quadratic matrices. -/
theorem current_synthesis_multiple_witnesses_do_not_reduce_OR10 :
    (∃ (x : Assignment 10) (s t : Assignment 3), s ≠ t ∧
      (manuscriptEq19AffineQubo 10 3 currentPairedF1 currentPairedF2).eval
        (joinAssignment x s) = 0 ∧
      (manuscriptEq19AffineQubo 10 3 currentPairedF1 currentPairedF2).eval
        (joinAssignment x t) = 0) ∧
    (∀ (m : Nat), m < 3 → ∀ (c : ℝ) (Q : Fin (10+m) → Fin (10+m) → ℝ),
      ¬ (∀ x : Assignment 10,
        (∃ s : Assignment m, c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s) = 0) ↔
          disjunction 10 x = true)) := by
  constructor
  · let x : Assignment 10 := fun i => decide (i.val < 6)
    let s : Assignment 3 := Fin.cases false (Fin.cases false (Fin.cases true Fin.elim0))
    let t : Assignment 3 := Fin.cases true (Fin.cases true (Fin.cases false Fin.elim0))
    refine ⟨x, s, t, ?_, ?_, ?_⟩
    · intro h
      have he := congrFun h 0
      contradiction
    · rw [manuscript_eq19_affine_qubo_join]
      decide
    · rw [manuscript_eq19_affine_qubo_join]
      decide
  · intro m hm c Q h
    have hl := current_cover_OR10_real_lower c Q h
    omega

end CryptoQUBO
