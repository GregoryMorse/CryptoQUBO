module
public import CryptoQUBO.AllClauses
@[expose] public section
namespace CryptoQUBO

abbrev orOutputAuxiliaryCount (k : Nat) := (k+1-1).log2

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

theorem or_output_clause_predicate (k : Nat) (r : Bool) (x : Assignment k) :
    disjunction (k+1)
      (clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x)) =
      (!r || disjunction k x) := by
  have he : clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x) =
      Fin.cases (!r) x := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i
    · cases r <;> rfl
    · simp [clauseLiteralAssignment,orOutputFlags]
  rw [he]
  rfl

def orOutputQubo (k : Nat) : Quadratic ((k+1)+(orOutputAuxiliaryCount k)) :=
  termsCompile
    (quadraticTermList (optimalSignedClauseQubo (k+1) (orOutputFlags k)) ++
     affineProduct [.constant 1,.linear (-1) (inputIndex (k+1) (orOutputAuxiliaryCount k) 0)]
       (populationAffine k (fun i => inputIndex (k+1) (orOutputAuxiliaryCount k) i.succ)))

theorem or_output_qubo_eval (k : Nat) (r : Bool) (x : Assignment k)
    (s : Assignment (orOutputAuxiliaryCount k)) :
    (orOutputQubo k).eval (joinAssignment (Fin.cases r x) s) =
      (optimalSignedClauseQubo (k+1) (orOutputFlags k)).eval
        (joinAssignment (Fin.cases r x) s) +
      (1-bit r)*(population k x : Int) := by
  rw [orOutputQubo,termsCompile_correct,termsEval_append,quadratic_term_list_eval,
    affineProduct_eval,populationAffine_correct]
  simp [affineEval,linearTermEval,joinAssignment_input]
  rfl

def orOutputCost (k : Nat) (r : Bool) (x : Assignment k) : Int :=
  (if !r || disjunction k x then 0 else 1) + (1-bit r)*(population k x : Int)

theorem or_output_cost_nonnegative (k : Nat) (r : Bool) (x : Assignment k) :
    0 ≤ orOutputCost k r x := by
  cases r <;> cases h : disjunction k x <;> simp [orOutputCost,bit,h] <;> omega

theorem or_output_cost_zero_iff (k : Nat) (r : Bool) (x : Assignment k) :
    orOutputCost k r x = 0 ↔ r = disjunction k x := by
  have hp := population_positive_iff k x
  cases r <;> cases h : disjunction k x <;>
    simp [orOutputCost,bit,h] at hp ⊢ <;> omega

theorem or_output_realizes_cost (k : Nat) :
    RealizesCost
      (fun (rx : Bool × Assignment k) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (orOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => orOutputCost k rx.1 rx.2) := by
  have hc := optimal_signed_clause_unit_cost (k+1) (orOutputFlags k)
  refine ⟨?_,?_⟩
  · intro rx s
    rw [or_output_qubo_eval]
    have hh := hc.lower_bound (Fin.cases rx.1 rx.2) s
    rw [or_output_clause_predicate] at hh
    unfold orOutputCost
    omega
  · intro rx
    obtain ⟨s,hs⟩ := hc.attained (Fin.cases rx.1 rx.2)
    refine ⟨s,?_⟩
    rw [or_output_qubo_eval,hs,or_output_clause_predicate]
    rfl

theorem or_output_encodes_equivalence (k : Nat) :
    Encodes
      (fun (rx : Bool × Assignment k) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (orOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => rx.1 = disjunction k rx.2) := by
  have hc := or_output_realizes_cost k
  refine ⟨?_,?_⟩
  · intro rx s
    change 0 ≤ (orOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s)
    have hn := or_output_cost_nonnegative k rx.1 rx.2
    have hl := hc.lower_bound rx s
    omega
  · intro rx
    constructor
    · rintro ⟨s,hs⟩
      have hn := or_output_cost_nonnegative k rx.1 rx.2
      have hl := hc.lower_bound rx s
      exact (or_output_cost_zero_iff k rx.1 rx.2).mp (by omega)
    · intro hx
      obtain ⟨s,hs⟩ := hc.attained rx
      exact ⟨s,by rw [hs,(or_output_cost_zero_iff k rx.1 rx.2).mpr hx]⟩

theorem or_output_auxiliary_count (k : Nat) : (orOutputAuxiliaryCount k) = k.log2 := by
  simp [orOutputAuxiliaryCount]

theorem conjunction_all_true (k : Nat) : conjunction k (fun _ => true) = true := by
  induction k with
  | zero => rfl
  | succ k ih => simpa [conjunction] using ih

theorem conjunction_de_morgan (k : Nat) (x : Assignment k) :
    conjunction k (fun i => !(x i)) = !(disjunction k x) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change (!(x 0) && conjunction k (fun i => !(x i.succ))) =
      !(x 0 || disjunction k (fun i => x i.succ))
    rw [ih]
    cases x 0 <;> cases disjunction k (fun i => x i.succ) <;> rfl

theorem conjunction_de_morgan_other (k : Nat) (x : Assignment k) :
    conjunction k x = !(disjunction k (fun i => !(x i))) := by
  simpa using conjunction_de_morgan k (fun i => !(x i))

theorem conjunction_or_distribution (k : Nat) (r : Bool) (x : Assignment k) :
    conjunction k (fun i => r || x i) = (r || conjunction k x) := by
  cases r <;> simp [conjunction_all_true]

theorem or_equivalence_boolean_cnf (k : Nat) (r : Bool) (x : Assignment k) :
    ((!r || disjunction k x) = true ∧
      conjunction k (fun i => r || !(x i)) = true) ↔ r = disjunction k x := by
  rw [conjunction_or_distribution,conjunction_de_morgan]
  cases r <;> cases disjunction k x <;> simp

theorem corrected_implication_population_sum (k : Nat) (r : Bool) (x : Assignment k) :
    sumFn k (fun i => (1-bit r)*bit (x i)) = (1-bit r)*(population k x : Int) := by
  rw [sumFn_left_mul,population_int_sum]

theorem head_tail_assignment (k : Nat) (z : Assignment (k+1)) :
    Fin.cases (z 0) (fun i => z i.succ) = z := by
  funext i
  exact Fin.cases rfl (fun _ => rfl) i

theorem or_output_encodes_assignments (k : Nat) :
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment ((orOutputAuxiliaryCount k))) =>
        (orOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = disjunction k (fun i => z i.succ)) := by
  have he := or_output_encodes_equivalence k
  refine ⟨?_,?_⟩
  · intro z s
    have hn := he.nonnegative (z 0,fun i => z i.succ) s
    change 0 ≤ (orOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) at hn
    rw [head_tail_assignment] at hn
    exact hn
  · intro z
    have hz := he.zero_iff (z 0,fun i => z i.succ)
    change (∃ s, (orOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) = 0) ↔
      z 0 = disjunction k (fun i => z i.succ) at hz
    rw [head_tail_assignment] at hz
    exact hz

end CryptoQUBO
