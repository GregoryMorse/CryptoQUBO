module
public import CryptoQUBO.ManuscriptPatternSearch
public import CryptoQUBO.ManuscriptQuadraticDisplays
@[expose] public section
namespace CryptoQUBO

def manuscriptTermMagnitude {n : Nat} : QTerm n → Nat
  | .constant c => c.natAbs
  | .linear c _ => c.natAbs
  | .product c _ _ => c.natAbs

def manuscriptTermsMagnitude {n : Nat} (ts : List (QTerm n)) : Nat :=
  (ts.map manuscriptTermMagnitude).sum

theorem manuscript_term_magnitude_bound {n : Nat} (term : QTerm n) (x : Assignment n) :
    (termEval x term).natAbs≤manuscriptTermMagnitude term := by
  cases term with
  | constant c => exact Nat.le_refl _
  | linear c i => cases hx : x i <;> simp [termEval,manuscriptTermMagnitude,bit,hx]
  | product c i j =>
    cases hx : x i <;> cases hy : x j <;>
      simp [termEval,manuscriptTermMagnitude,bit,hx,hy]

theorem manuscript_terms_magnitude_bound {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) : (termsEval ts x).natAbs≤manuscriptTermsMagnitude ts := by
  induction ts with
  | nil => simp [termsEval,manuscriptTermsMagnitude]
  | cons t ts ih =>
    have ht := manuscript_term_magnitude_bound t x
    have ha := Int.natAbs_add_le (termEval x t) (termsEval ts x)
    change (termEval x t+termsEval ts x).natAbs≤_
    change _≤manuscriptTermMagnitude t+manuscriptTermsMagnitude ts
    omega

def manuscriptGeneralPatternCap {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) : Int :=
  (manuscriptTermsMagnitude (manuscriptGeneralPatternTerms c) : Int)+1

theorem manuscript_general_pattern_cap_positive {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) : 1≤manuscriptGeneralPatternCap c := by
  unfold manuscriptGeneralPatternCap
  omega

theorem manuscript_general_pattern_energy_bound {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) (x : Assignment n) (s : Assignment aux) :
    manuscriptGeneralPatternEnergy c x s≤manuscriptGeneralPatternCap c := by
  have habs := manuscript_terms_magnitude_bound (manuscriptGeneralPatternTerms c)
    (joinAssignment x s)
  have hle := Int.le_natAbs (a:=termsEval (manuscriptGeneralPatternTerms c) (joinAssignment x s))
  rw [← manuscript_general_pattern_eq6,manuscriptGeneralPatternQubo,termsCompile_correct]
  unfold manuscriptGeneralPatternCap
  omega

theorem manuscript_general_pattern_bounded_ilp_complete {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) (relation : Assignment n → Prop) :
    manuscriptBoundedEnumeratedILP aux (manuscriptGeneralPatternEnergy c) relation
        (manuscriptGeneralPatternCap c) ↔
      Encodes (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s)) relation := by
  rw [manuscript_general_pattern_encodes_iff]
  exact manuscript_bounded_enumerated_ilp_iff aux (manuscriptGeneralPatternEnergy c)
    relation (manuscriptGeneralPatternCap c) (manuscript_general_pattern_cap_positive c)
    (manuscript_general_pattern_energy_bound c)

end CryptoQUBO
