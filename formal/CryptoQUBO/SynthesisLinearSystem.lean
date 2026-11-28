module
public import CryptoQUBO.CurrentILPSourceContracts
@[expose] public section
namespace CryptoQUBO

/-- A truth row with only linear slack inequalities. Selector integrality is
    represented by Bool; energy is the coefficient-linear row, not a variable
    product. Positive caps are the manuscript's explicit slack domain. -/
def synthesisLinearRow (size : Nat) (energy : Fin size → Int)
    (satisfying : Prop) (cap : Int) : Prop :=
  ∃ k : Assignment size, ∃ t u : Fin size → Int,
    (∀ i, 1 ≤ t i ∧ t i ≤ cap ∧ energy i - u i = 0 ∧
      0 ≤ u i ∧ u i ≤ cap * bit (k i) ∧
      t i - cap * (1 - bit (k i)) ≤ u i ∧ u i ≤ t i) ∧
    (satisfying → population size k < size) ∧
    (¬satisfying → ∀ i, k i = true)

theorem synthesis_linear_row_exact (size : Nat) (energy : Fin size → Int)
    (satisfying : Prop) (cap : Int) :
    synthesisLinearRow size energy satisfying cap ↔
      (satisfying → manuscriptSelectorRow size energy cap) ∧
      (¬satisfying → ∀ i, ∃ t, 1 ≤ t ∧ t ≤ cap ∧
        manuscriptTildeEnergy (energy i) true t = 0) := by
  classical
  constructor
  · rintro ⟨k,t,u,hrows,hyes,hno⟩
    have hz : ∀ i, manuscriptTildeEnergy (energy i) (k i) (t i) = 0 := by
      intro i
      have h := hrows i
      apply (current_ilp_linear_slack_equation _ _ cap _ h.1 h.2.1).mpr
      exact ⟨u i,h.2.2.1,h.2.2.2⟩
    constructor
    · intro hx
      exact ⟨k,t,fun i => ⟨(hrows i).1,(hrows i).2.1,hz i⟩,hyes hx⟩
    · intro hx i
      exact ⟨t i,(hrows i).1,(hrows i).2.1,by simpa [hno hx i] using hz i⟩
  · rintro ⟨hyes,hno⟩
    by_cases hx : satisfying
    · obtain ⟨k,t,ht,hcount⟩ := hyes hx
      refine ⟨k,t,energy,?_,fun _ => hcount,fun hn => False.elim (hn hx)⟩
      intro i
      have hi := ht i
      refine ⟨hi.1,hi.2.1,by omega,?_⟩
      apply (current_ilp_slack_linearization _ _ cap _ hi.1 hi.2.1).mp
      exact (manuscript_tilde_zero_iff _ _ _).mp hi.2.2
    · choose t ht using hno hx
      refine ⟨fun _ => true,t,energy,?_,fun hh => False.elim (hx hh),fun _ _ => rfl⟩
      intro i
      have hi := ht i
      refine ⟨hi.1,hi.2.1,by omega,?_⟩
      apply (current_ilp_slack_linearization _ _ cap true hi.1 hi.2.1).mp
      exact (manuscript_tilde_zero_iff _ _ _).mp hi.2.2

/-- One simultaneous family of selectors and slacks, with independent
    selector-count constraints for every satisfying primary assignment. -/
def synthesisLinearSystem {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int) : Prop :=
  ∃ k : X → Assignment (2^m), ∃ t u : X → Fin (2^m) → Int,
    ∀ x, (∀ i, 1 ≤ t x i ∧ t x i ≤ cap ∧
      manuscriptEnumeratedEnergy m energy x i - u x i = 0 ∧
      0 ≤ u x i ∧ u x i ≤ cap * bit (k x i) ∧
      t x i - cap * (1 - bit (k x i)) ≤ u x i ∧ u x i ≤ t x i) ∧
      (relation x → population (2^m) (k x) < 2^m) ∧
      (¬relation x → ∀ i, k x i = true)

theorem synthesis_linear_system_enumerated_iff {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int) :
    synthesisLinearSystem m energy relation cap ↔
      manuscriptBoundedEnumeratedILP m energy relation cap := by
  classical
  have hchoice : synthesisLinearSystem m energy relation cap ↔
      ∀ x, synthesisLinearRow (2^m) (manuscriptEnumeratedEnergy m energy x)
        (relation x) cap := by
    constructor
    · rintro ⟨k,t,u,h⟩ x
      exact ⟨k x,t x,u x,h x⟩
    · intro h
      choose k t u hh using h
      exact ⟨k,t,u,hh⟩
  rw [hchoice]
  simp only [synthesis_linear_row_exact, manuscriptBoundedEnumeratedILP]
  exact forall_and

theorem synthesis_linear_system_encodes_iff {X : Type} (m : Nat)
    (energy : X → Assignment m → Int) (relation : X → Prop) (cap : Int)
    (hcap : 1 ≤ cap) (hbound : ∀ x a, energy x a ≤ cap) :
    synthesisLinearSystem m energy relation cap ↔ Encodes energy relation := by
  rw [synthesis_linear_system_enumerated_iff]
  exact manuscript_bounded_enumerated_ilp_iff m energy relation cap hcap hbound

/-- Relative completeness in exactly the supplied coefficient domain. The cap
    premise covers every candidate in that domain, not just a solver result. -/
theorem synthesis_linear_candidate_feasibility_iff {C X : Type} (m : Nat)
    (within : C → Prop) (energy : C → X → Assignment m → Int)
    (relation : X → Prop) (cap : Int) (hcap : 1 ≤ cap)
    (hbound : ∀ c, within c → ∀ x a, energy c x a ≤ cap) :
    (∃ c, within c ∧ synthesisLinearSystem m (energy c) relation cap) ↔
      ∃ c, within c ∧ Encodes (energy c) relation := by
  constructor <;> rintro ⟨c,hc,h⟩
  · exact ⟨c,hc,(synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound c hc)).mp h⟩
  · exact ⟨c,hc,(synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound c hc)).mpr h⟩

/-- The same feasible set gives the same minima for any stated coefficient
    objective; this makes no claim of unrestricted auxiliary optimality. -/
theorem synthesis_linear_candidate_minimizes_iff {C X : Type} (m : Nat)
    (within : C → Prop) (energy : C → X → Assignment m → Int)
    (relation : X → Prop) (cap : Int) (hcap : 1 ≤ cap)
    (hbound : ∀ c, within c → ∀ x a, energy c x a ≤ cap)
    (objective : C → Int) (c : C) :
    (within c ∧ synthesisLinearSystem m (energy c) relation cap ∧
      ∀ d, within d → synthesisLinearSystem m (energy d) relation cap →
        objective c ≤ objective d) ↔
    (within c ∧ Encodes (energy c) relation ∧
      ∀ d, within d → Encodes (energy d) relation → objective c ≤ objective d) := by
  constructor <;> rintro ⟨hc,hcrows,hmin⟩
  · refine ⟨hc,(synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound c hc)).mp hcrows,?_⟩
    intro d hd he
    exact hmin d hd ((synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound d hd)).mpr he)
  · refine ⟨hc,(synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound c hc)).mpr hcrows,?_⟩
    intro d hd he
    exact hmin d hd ((synthesis_linear_system_encodes_iff m _ relation cap hcap (hbound d hd)).mp he)

/-- Every integer coefficient candidate has a proved positive cap, including
    zero coefficients and n=m=0. This is a per-candidate certificate; its cap
    is not advertised as a fixed linear-program parameter during search. -/
theorem synthesis_linear_manuscript_candidate_iff {n m : Nat}
    (c : ManuscriptPatternCoefficients n m) (relation : Assignment n → Prop) :
    synthesisLinearSystem m (manuscriptGeneralPatternEnergy c) relation
        (manuscriptGeneralPatternCap c) ↔
      Encodes (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s))
        relation := by
  rw [synthesis_linear_system_enumerated_iff]
  exact manuscript_general_pattern_bounded_ilp_complete c relation

theorem synthesis_linear_manuscript_domain_iff {n m : Nat}
    (within : ManuscriptPatternCoefficients n m → Prop)
    (relation : Assignment n → Prop) :
    (∃ c, within c ∧ synthesisLinearSystem m (manuscriptGeneralPatternEnergy c)
      relation (manuscriptGeneralPatternCap c)) ↔
    ∃ c, within c ∧ Encodes
      (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s)) relation := by
  constructor <;> rintro ⟨c,hc,h⟩
  · exact ⟨c,hc,(synthesis_linear_manuscript_candidate_iff c relation).mp h⟩
  · exact ⟨c,hc,(synthesis_linear_manuscript_candidate_iff c relation).mpr h⟩

end CryptoQUBO
