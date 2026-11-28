module
public import CryptoQUBO.OrOutput
public import CryptoQUBO.RangeMinimum
@[expose] public section
namespace CryptoQUBO

theorem complement_head_tail_assignment (k : Nat) (r : Bool) (x : Assignment k) :
    clauseLiteralAssignment (fun _ => true : Assignment (k+1)) (Fin.cases r x) =
      Fin.cases (!r) (fun i => !(x i)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · cases r <;> rfl
  · cases x j <;> rfl

def andOutputQubo (k : Nat) : Quadratic ((k+1)+orOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (orOutputAuxiliaryCount k) (fun _ => true) (orOutputQubo k)

theorem and_output_qubo_eval (k : Nat) (r : Bool) (x : Assignment k)
    (s : Assignment (orOutputAuxiliaryCount k)) :
    (andOutputQubo k).eval (joinAssignment (Fin.cases r x) s) =
      (orOutputQubo k).eval (joinAssignment (Fin.cases (!r) (fun i => !(x i))) s) := by
  rw [andOutputQubo,flip_input_qubo_eval,complement_head_tail_assignment]

def andOutputCost (k : Nat) (r : Bool) (x : Assignment k) : Int :=
  orOutputCost k (!r) (fun i => !(x i))

theorem and_output_cost_nonnegative (k : Nat) (r : Bool) (x : Assignment k) :
    0 ≤ andOutputCost k r x :=
  or_output_cost_nonnegative k (!r) (fun i => !(x i))

theorem complement_or_and_relation (k : Nat) (r : Bool) (x : Assignment k) :
    ((!r) = disjunction k (fun i => !(x i))) ↔ r = conjunction k x := by
  have hd := conjunction_de_morgan_other k x
  constructor
  · intro h
    have he := congrArg Bool.not h
    simpa only [Bool.not_not,← hd] using he
  · intro h
    rw [h,hd]
    simp

theorem and_output_cost_zero_iff (k : Nat) (r : Bool) (x : Assignment k) :
    andOutputCost k r x = 0 ↔ r = conjunction k x := by
  rw [andOutputCost,or_output_cost_zero_iff,complement_or_and_relation]

theorem and_output_realizes_cost (k : Nat) :
    RealizesCost
      (fun (rx : Bool × Assignment k) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (andOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => andOutputCost k rx.1 rx.2) := by
  have he := or_output_realizes_cost k
  refine ⟨?_,?_⟩
  · intro rx s
    rw [and_output_qubo_eval]
    exact he.lower_bound (!rx.1,fun i => !(rx.2 i)) s
  · intro rx
    obtain ⟨s,hs⟩ := he.attained (!rx.1,fun i => !(rx.2 i))
    exact ⟨s,by rw [and_output_qubo_eval]; exact hs⟩

theorem and_output_encodes_equivalence (k : Nat) :
    Encodes
      (fun (rx : Bool × Assignment k) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (andOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s))
      (fun rx => rx.1 = conjunction k rx.2) := by
  have he := and_output_realizes_cost k
  refine ⟨?_,?_⟩
  · intro rx s
    change 0 ≤ (andOutputQubo k).eval (joinAssignment (Fin.cases rx.1 rx.2) s)
    have hn := and_output_cost_nonnegative k rx.1 rx.2
    have hl := he.lower_bound rx s
    omega
  · intro rx
    constructor
    · rintro ⟨s,hs⟩
      have hn := and_output_cost_nonnegative k rx.1 rx.2
      have hl := he.lower_bound rx s
      exact (and_output_cost_zero_iff k rx.1 rx.2).mp (by omega)
    · intro hx
      obtain ⟨s,hs⟩ := he.attained rx
      exact ⟨s,by rw [hs,(and_output_cost_zero_iff k rx.1 rx.2).mpr hx]⟩

theorem and_output_encodes_assignments (k : Nat) :
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (andOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = conjunction k (fun i => z i.succ)) := by
  have he := and_output_encodes_equivalence k
  refine ⟨?_,?_⟩
  · intro z s
    have hn := he.nonnegative (z 0,fun i => z i.succ) s
    change 0 ≤ (andOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) at hn
    rw [head_tail_assignment] at hn
    exact hn
  · intro z
    have hz := he.zero_iff (z 0,fun i => z i.succ)
    change (∃ s, (andOutputQubo k).eval
      (joinAssignment (Fin.cases (z 0) (fun i => z i.succ)) s) = 0) ↔
      z 0 = conjunction k (fun i => z i.succ) at hz
    rw [head_tail_assignment] at hz
    exact hz

theorem and_equivalence_boolean_cnf (k : Nat) (r : Bool) (x : Assignment k) :
    (conjunction k (fun i => !r || x i) = true ∧
      (r || disjunction k (fun i => !(x i))) = true) ↔ r = conjunction k x := by
  have hd := congrArg Bool.not (conjunction_de_morgan_other k x)
  have ho : disjunction k (fun i => !(x i)) = !(conjunction k x) := by
    simpa only [Bool.not_not] using hd.symm
  rw [conjunction_or_distribution,ho]
  cases r <;> cases conjunction k x <;> simp

theorem and_output_cost_literal (k : Nat) (r : Bool) (x : Assignment k) :
    andOutputCost k r x =
      (if r || !(conjunction k x) then 0 else 1) +
        bit r*((k : Int)-(population k x : Int)) := by
  have hd := congrArg Bool.not (conjunction_de_morgan_other k x)
  have ho : disjunction k (fun i => !(x i)) = !(conjunction k x) := by
    simpa only [Bool.not_not] using hd.symm
  have hb := population_bound k x
  rw [andOutputCost,orOutputCost,population_complement_assignment,ho]
  have hcast : ((k-population k x : Nat) : Int) =
      (k : Int)-(population k x : Int) := by omega
  rw [hcast]
  cases r <;> simp [bit]

end CryptoQUBO
