module
public import CryptoQUBO.CurrentPairedParagraph
public import CryptoQUBO.ManuscriptPatternBounds
@[expose] public section
namespace CryptoQUBO

/-- The lower bound quantifies over every real matrix and constant, even without
    a nonnegativity hypothesis. It is not restricted to paired-root formulas. -/
theorem current_cover_OR10_real_lower {m : Nat} (c : ℝ)
    (Q : Fin (10+m) → Fin (10+m) → ℝ)
    (hz : ∀ x : Assignment 10,
      (∃ s : Assignment m, c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s)=0) ↔
      disjunction 10 x=true) : 3≤m := by
  have h:=real_OR_arbitrary_real_auxiliary_log_lower_bound c Q hz
  have hlog : (10-1 : Nat).log2=3 := by decide
  simpa only [hlog] using h

theorem current_cover_OR10_integer_lower {m : Nat} (q : Quadratic (10+m))
    (he : Encodes (fun (x : Assignment 10) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => disjunction 10 x=true)) : 3≤m := by
  exact current_cover_OR10_real_lower _ _ (real_joined_matrix_encodes_of_int q _ he).zero_iff

theorem current_cover_OR10_attained :
    ∃ q : Quadratic (10+3),
      Encodes (fun (x : Assignment 10) (s : Assignment 3) => q.eval (joinAssignment x s))
        (fun x => disjunction 10 x=true) :=
  ⟨manuscriptEq19AffineQubo 10 3 currentPairedF1 currentPairedF2,
    current_paired_example_compiled_OR⟩

theorem current_cover_OR10_real_attained :
    ∃ (c : ℝ) (Q : Fin (10+3) → Fin (10+3) → ℝ),
      RealEncodes (fun (x : Assignment 10) (s : Assignment 3) =>
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => disjunction 10 x=true) := by
  obtain ⟨q,hq⟩:=current_cover_OR10_attained
  exact ⟨q.constant,realIntegerQuadraticMatrix q,real_joined_matrix_encodes_of_int q _ hq⟩

/-- Actual finite set coverage, with one two-root set per Boolean auxiliary
    assignment. Nonnegativity and exclusion of zero remain separate conditions. -/
def currentRootCoverSet {A : Type} (f₁ f₂ : A → Int) : Set Nat :=
  {p | ∃ a, f₁ a=(p : Int) ∨ f₂ a=(p : Int)}

theorem current_cover_set_iff {A : Type} (n : Nat) (f₁ f₂ : A → Int) :
    Set.Icc 1 n ⊆ currentRootCoverSet f₁ f₂ ↔ manuscriptOrRootCoverage n f₁ f₂ := by
  constructor
  · intro h p hp hpn
    exact h ⟨hp,hpn⟩
  · intro h p hp
    exact h p hp.1 hp.2

theorem current_cover_full_contract {A : Type} (n : Nat) (f₁ f₂ : A → Int) :
    Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true) ↔
      manuscriptEq19FiniteNonnegative n f₁ f₂ ∧ manuscriptEq19AvoidsZero f₁ f₂ ∧
        Set.Icc 1 n ⊆ currentRootCoverSet f₁ f₂ := by
  rw [current_cover_set_iff]
  exact manuscript_eq19_full_finite_characterization n f₁ f₂

theorem current_cover_OR10_root_sets :
    Set.Icc 1 10 ⊆ currentRootCoverSet (affineEval currentPairedF1)
      (affineEval currentPairedF2) :=
  (current_cover_set_iff _ _ _).mpr current_paired_example_root_coverage

theorem current_cover_OR10_enumerated_lower {m : Nat}
    (c : ManuscriptPatternCoefficients 10 m)
    (h : manuscriptEnumeratedPattern m (manuscriptGeneralPatternEnergy c)
      (fun x => disjunction 10 x=true)) : 3≤m := by
  apply current_cover_OR10_integer_lower (manuscriptGeneralPatternQubo c)
  apply (manuscript_general_pattern_encodes_iff c _).mpr
  exact (manuscript_enumerated_pattern_iff_encodes m _ _).mp h

theorem current_cover_OR10_bounded_ILP_lower {m : Nat}
    (c : ManuscriptPatternCoefficients 10 m) (cap : Int) (hcap : 1≤cap)
    (hbound : ∀ x s, manuscriptGeneralPatternEnergy c x s≤cap)
    (h : manuscriptBoundedEnumeratedILP m (manuscriptGeneralPatternEnergy c)
      (fun x => disjunction 10 x=true) cap) : 3≤m := by
  apply current_cover_OR10_integer_lower (manuscriptGeneralPatternQubo c)
  apply (manuscript_general_pattern_encodes_iff c _).mpr
  exact (manuscript_bounded_enumerated_ilp_iff m _ _ cap hcap hbound).mp h

/-- Each coefficient candidate has a proved finite energy bound; none is silently
    excluded by a single fixed search bound. This is an impossibility theorem,
    not a report that a historical numerical solver run was recovered. -/
theorem current_cover_OR10_all_coefficients_ILP_impossible {m : Nat} (hm : m<3)
    (c : ManuscriptPatternCoefficients 10 m) :
    ¬ manuscriptBoundedEnumeratedILP m (manuscriptGeneralPatternEnergy c)
      (fun x => disjunction 10 x=true) (manuscriptGeneralPatternCap c) := by
  intro h
  have hl:=current_cover_OR10_bounded_ILP_lower c (manuscriptGeneralPatternCap c)
    (manuscript_general_pattern_cap_positive c) (manuscript_general_pattern_energy_bound c) h
  omega

/-- Exact linear integer inequalities replacing the bounded binary-times-slack
    equation. At fixed Boolean inputs the QUBO energy is linear in coefficients. -/
theorem current_cover_bounded_binary_slack_linear (value t cap : Int) (k : Bool)
    (ht : 1≤t) (hcap : t≤cap) :
    manuscriptTildeEnergy value k t=0 ↔
      0≤value ∧ value≤cap*bit k ∧ t-cap*(1-bit k)≤value ∧ value≤t := by
  rw [manuscript_tilde_zero_iff]
  cases k <;> simp [bit] <;> omega

def currentLinearSelectorRow (size : Nat) (energy : Fin size → Int) (cap : Int) : Prop :=
  ∃ k : Assignment size, ∃ t : Fin size → Int,
    (∀ i, 1≤t i ∧ t i≤cap ∧ 0≤energy i ∧ energy i≤cap*bit (k i) ∧
      t i-cap*(1-bit (k i))≤energy i ∧ energy i≤t i) ∧ population size k<size

theorem current_cover_linear_selector_row_iff (size : Nat)
    (energy : Fin size → Int) (cap : Int) :
    currentLinearSelectorRow size energy cap ↔ manuscriptSelectorRow size energy cap := by
  constructor
  · rintro ⟨k,t,h,hcount⟩
    refine ⟨k,t,?_,hcount⟩
    intro i
    exact ⟨(h i).1,(h i).2.1,
      (current_cover_bounded_binary_slack_linear _ _ _ _ (h i).1 (h i).2.1).mpr (h i).2.2⟩
  · rintro ⟨k,t,h,hcount⟩
    refine ⟨k,t,?_,hcount⟩
    intro i
    exact ⟨(h i).1,(h i).2.1,
      (current_cover_bounded_binary_slack_linear _ _ _ _ (h i).1 (h i).2.1).mp (h i).2.2⟩

end CryptoQUBO
