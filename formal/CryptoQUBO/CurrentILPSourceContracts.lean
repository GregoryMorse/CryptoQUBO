module
public import CryptoQUBO.RealIntegerProgram
public import CryptoQUBO.RealMatrixExtrema
public import CryptoQUBO.ManuscriptPatternBounds
public import CryptoQUBO.ManuscriptMixedIndexCorrection
public import CryptoQUBO.ConstraintFamily
@[expose] public section
namespace CryptoQUBO

open scoped BigOperators

/-- Real parameters and integer decision variables, at every finite dimension. -/
theorem current_ilp_integer_decision_domain {n : Nat} (x : Fin n → Int) (i : Fin n) :
    ∃ z : Int, (x i : ℝ) = (z : ℝ) := ⟨x i, rfl⟩

theorem current_ilp_infeasible_iff {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) :
    (¬ ∃ x : Fin n → Int, p.feasible x) ↔ ∀ x, ¬ p.feasible x := by
  simp only [not_exists]

theorem current_ilp_zero_objective_minimizes_iff {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities)
    (hc : ∀ i, p.objective i = 0) (x : Fin n → Int) :
    p.minimizes x ↔ p.feasible x := by
  constructor
  · exact fun h => h.1
  · intro h
    refine ⟨h, ?_⟩
    intro y _
    simp [realIntegerDot, hc]

theorem current_ilp_boolean_substitution_domain {m : Nat} (s : Assignment m) (i : Fin m) :
    bit (s i) = 0 ∨ bit (s i) = 1 := by
  cases s i <;> simp [bit]

/-- Functional substitution is a separate equivalence contract. -/
theorem current_ilp_substitution_function_equivalence {n m : Nat}
    (f : Assignment n → Assignment m) (x : Assignment n) (s : Assignment m) :
    s = f x ↔ ∀ i, s i = f x i := by
  exact ⟨fun h i => congrFun h i, fun h => funext h⟩

/-- Exact linear inequalities for the positive bounded binary slack. -/
theorem current_ilp_slack_linearization (u t cap : Int) (k : Bool)
    (ht : 1 ≤ t) (hcap : t ≤ cap) :
    u = bit k * t ↔
      0 ≤ u ∧ u ≤ cap * bit k ∧ t - cap * (1-bit k) ≤ u ∧ u ≤ t := by
  cases k <;> simp [bit] <;> omega

theorem current_ilp_linear_slack_equation (value t cap : Int) (k : Bool)
    (ht : 1 ≤ t) (hcap : t ≤ cap) :
    manuscriptTildeEnergy value k t = 0 ↔
      ∃ u : Int, value-u = 0 ∧
        0 ≤ u ∧ u ≤ cap * bit k ∧ t-cap*(1-bit k) ≤ u ∧ u ≤ t := by
  rw [manuscript_tilde_zero_iff]
  constructor
  · intro h
    exact ⟨value, by omega, (current_ilp_slack_linearization value t cap k ht hcap).mp h⟩
  · rintro ⟨u, he, hl⟩
    have hu := (current_ilp_slack_linearization u t cap k ht hcap).mpr hl
    omega

/-- Eq12 retains a selector count condition independently for every min-term. -/
theorem current_ilp_multiple_min_term_rows {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int)
    (hcap : 1 ≤ cap) :
    (∀ x, relation x →
      manuscriptSelectorRow (2^m) (manuscriptEnumeratedEnergy m energy x) cap) ↔
    (∀ x, relation x →
      (∀ a, 0 ≤ energy x a ∧ energy x a ≤ cap) ∧ ∃ a, energy x a = 0) := by
  constructor
  · intro h x hx
    have hr := (manuscript_selector_row_iff _ _ cap hcap).mp (h x hx)
    exact ⟨(manuscript_aux_forall_iff m _).mp hr.1,
      (manuscript_aux_exists_iff m _).mp hr.2⟩
  · intro h x hx
    apply (manuscript_selector_row_iff _ _ cap hcap).mpr
    exact ⟨(manuscript_aux_forall_iff m _).mpr (h x hx).1,
      (manuscript_aux_exists_iff m _).mpr (h x hx).2⟩

theorem current_ilp_selector_population_unique_iff (size : Nat)
    (k : Assignment size) :
    population size k + 1 = size ↔
      ∃ i, k i = false ∧ ∀ j, k j = false → j = i := by
  have hc := corrected_population_complement size k
  have h := corrected_population_one_iff_unique size (fun i => !(k i))
  have hn : population size k + 1 = size ↔ population size (fun i => !(k i)) = 1 := by
    omega
  rw [hn, h]
  simp

theorem current_ilp_unique_zero_iff_unique_selector (size : Nat)
    (k : Assignment size) (t energy : Fin size → Int)
    (ht : ∀ i, 1 ≤ t i)
    (he : ∀ i, manuscriptTildeEnergy (energy i) (k i) (t i) = 0) :
    (∃ i, energy i = 0 ∧ ∀ j, energy j = 0 → j = i) ↔
      population size k + 1 = size := by
  rw [current_ilp_selector_population_unique_iff]
  have hz : ∀ i, energy i = 0 ↔ k i = false :=
    fun i => manuscript_tilde_valid_selector_iff _ _ _ (ht i) (he i)
  constructor
  · rintro ⟨i, hi, hu⟩
    exact ⟨i, (hz i).mp hi, fun j hj => hu j ((hz j).mpr hj)⟩
  · rintro ⟨i, hi, hu⟩
    exact ⟨i, (hz i).mpr hi, fun j hj => hu j ((hz j).mp hj)⟩

/-- The count is one per row because uniqueness is assumed, independently of
    the number of auxiliary variables being globally minimal. -/
theorem current_ilp_total_zero_selectors_under_uniqueness (rows size : Nat)
    (k : Fin rows → Assignment size)
    (hu : ∀ l, ∃ i, k l i = false ∧ ∀ j, k l j = false → j = i) :
    sumFn rows (fun l => (population size (fun i => !(k l i)) : Int)) = (rows : Int) := by
  have hone : ∀ l, population size (fun i => !(k l i)) = 1 := by
    intro l
    have hc := corrected_population_complement size (k l)
    have h := (current_ilp_selector_population_unique_iff size (k l)).mpr (hu l)
    omega
  rw [sumFn_congr rows _ (fun _ => 1) (fun l => by rw [hone l]; rfl)]
  simp [sumFn]

/-- Count distinct complete satisfying assignments, rather than possibly
    duplicated rows in an input list. -/
theorem current_ilp_zero_entries_equal_min_terms {n m : Nat}
    (relation : Assignment n → Prop) [DecidablePred relation]
    (k : Assignment n → Assignment (2^m))
    (hu : ∀ x, relation x →
      ∃ i, k x i = false ∧ ∀ j, k x j = false → j = i) :
    (∑ x : {x : Assignment n // relation x},
      (population (2^m) (fun i => !(k x.val i)) : Int)) =
      (Fintype.card {x : Assignment n // relation x} : Int) := by
  have hone : ∀ x : {x : Assignment n // relation x},
      population (2^m) (fun i => !(k x.val i)) = 1 := by
    intro x
    have hc := corrected_population_complement (2^m) (k x.val)
    have h := (current_ilp_selector_population_unique_iff (2^m) (k x.val)).mpr
      (hu x.val x.property)
    omega
  simp_rw [hone]
  simp

/-- Every actual zero witness is retained by the compiled sum. Components
    have disjoint auxiliary registers and share the full primary assignment. -/
theorem current_ilp_composed_qubo_all_witnesses {n : Nat}
    (cs : List (CompiledConstraint n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x) := constraint_family_encodes cs

theorem current_ilp_whole_assignment_satisfies_each_part {n : Nat}
    (cs : List (CompiledConstraint n)) (x : Assignment n)
    (h : ∀ c ∈ cs, c.relation x) (c : CompiledConstraint n) (hc : c ∈ cs) :
    c.relation x := h c hc

theorem current_ilp_each_min_term_has_valid_auxiliary {n m : Nat}
    (c : ManuscriptPatternCoefficients n m) (relation : Assignment n → Prop)
    (h : manuscriptBoundedEnumeratedILP m (manuscriptGeneralPatternEnergy c)
      relation (manuscriptGeneralPatternCap c)) (x : Assignment n) (hx : relation x) :
    ∃ s : Assignment m, (manuscriptGeneralPatternQubo c).eval (joinAssignment x s) = 0 :=
  ((manuscript_general_pattern_bounded_ilp_complete c relation).mp h).zero_iff x |>.mpr hx

/-- No fixed coefficient box is silently imposed by the candidate-specific cap. -/
theorem current_ilp_every_coefficient_candidate_complete {n m : Nat}
    (c : ManuscriptPatternCoefficients n m) (relation : Assignment n → Prop) :
    manuscriptBoundedEnumeratedILP m (manuscriptGeneralPatternEnergy c)
      relation (manuscriptGeneralPatternCap c) ↔
    Encodes (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s)) relation :=
  manuscript_general_pattern_bounded_ilp_complete c relation

end CryptoQUBO
