module
public import CryptoQUBO.CircuitCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def circuitEqualityConstraint {n : Nat} (output input : Fin n) : CompiledConstraint n :=
  circuitGateConstraint output
    {kind:=.xorGate,arity:=1,inputWires:=fun _ => input,negations:=fun _ => false}

theorem circuit_equality_constraint_relation {n : Nat} (output input : Fin n)
    (z : Assignment n) :
    (circuitEqualityConstraint output input).relation z ↔ z output = z input := by
  rw [circuitEqualityConstraint,circuit_gate_constraint_relation]
  simp [circuitGateValue,booleanGateValue,parity,clauseLiteralAssignment]

theorem pullback_constraint_list_relation {n k : Nat} (w : Fin k → Fin n)
    (cs : List (CompiledConstraint k)) (z : Assignment n) :
    (∀ q ∈ cs.map (pullbackCompiledConstraint w), q.relation z) ↔
      ∀ q ∈ cs, q.relation (fun i => z (w i)) := by
  simp only [List.forall_mem_map]
  rfl

def observedCircuitConstraints {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) : List (CompiledConstraint ((n+k)+m)) :=
  (circuitConstraints c).map (pullbackCompiledConstraint (inputIndex (n+k) m)) ++
    List.ofFn (fun i => circuitEqualityConstraint
      (auxIndex (n+k) m i) (inputIndex (n+k) m (observations i)))

theorem observed_circuit_constraints_relation {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) (z : Assignment (n+k)) (y : Assignment m) :
    (∀ q ∈ observedCircuitConstraints c observations, q.relation (joinAssignment z y)) ↔
      CircuitRelation c z ∧ ∀ i, y i = z (observations i) := by
  rw [observedCircuitConstraints,List.forall_mem_append,pullback_constraint_list_relation,
    constraint_family_of_fn_relation]
  simp only [joinAssignment_input,circuit_equality_constraint_relation,joinAssignment_aux]
  rw [circuit_constraints_relation]

def reorderCircuitObservableWires (n k m : Nat) :
    Fin ((n+k)+m) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩

theorem reorder_circuit_observable_assignment (n k m : Nat)
    (x : Assignment n) (r : Assignment k) (y : Assignment m) :
    (fun i => joinAssignment (joinAssignment x y) r
        (reorderCircuitObservableWires n k m i)) =
      joinAssignment (joinAssignment x r) y := by
  funext i
  by_cases h1 : i.val<n
  · have h2 : i.val<n+k := by omega
    have h3 : i.val<n+m := by omega
    simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3]
  · by_cases h2 : i.val<n+k
    · have h3 : ¬ i.val+m<n+m := by omega
      simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3]
      apply congrArg r
      apply Fin.ext
      change i.val+m-(n+m) = i.val-n
      omega
    · have h3 : i.val-k<n+m := by have hi := i.isLt; omega
      have h4 : ¬ i.val-k<n := by omega
      simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3,h4]
      apply congrArg y
      apply Fin.ext
      change i.val-k-n = i.val-(n+k)
      omega

def observedCircuitStateQubo {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :
    Quadratic (((n+m)+k)+constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) :=
  pullbackPrimaryQubo ((n+m)+k) ((n+k)+m)
    (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations))
    (reorderCircuitObservableWires n k m)
    (constraintFamilyQubo (observedCircuitConstraints c observations))

theorem observed_circuit_state_qubo_eval {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) (x : Assignment n) (r : Assignment k)
    (y : Assignment m)
    (s : Assignment (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations))) :
    (observedCircuitStateQubo c observations).eval
      (joinAssignment (joinAssignment (joinAssignment x y) r) s) =
      (constraintFamilyQubo (observedCircuitConstraints c observations)).eval
        (joinAssignment (joinAssignment (joinAssignment x r) y) s) := by
  rw [observedCircuitStateQubo,pullback_primary_qubo_eval,
    reorder_circuit_observable_assignment]

abbrev observedCircuitAuxiliaryCount {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :=
  k + constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)

def observedCircuitQubo {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :
    Quadratic ((n+m)+observedCircuitAuxiliaryCount c observations) :=
  existentialPrimaryQubo (n+m) k
    (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations))
    (observedCircuitStateQubo c observations)

theorem observed_circuit_zero_projection {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) (x : Assignment n) (y : Assignment m) :
    (∃ r : Assignment k, ∀ q ∈ observedCircuitConstraints c observations,
      q.relation (joinAssignment (joinAssignment x r) y)) ↔
      ∀ i, y i = circuitEvaluation c x (observations i) := by
  constructor
  · rintro ⟨r,hr⟩
    obtain ⟨hc,ho⟩ := (observed_circuit_constraints_relation c observations _ _).mp hr
    have hinit : circuitInitialAssignment n k (joinAssignment x r) = x := by
      funext i
      exact joinAssignment_input x r i
    have he := (circuit_relation_iff_evaluation c _).mp hc
    rw [hinit] at he
    simpa only [he] using ho
  · intro hy
    let r : Assignment k := fun i => circuitEvaluation c x (auxIndex n k i)
    have he : joinAssignment x r = circuitEvaluation c x := by
      have hs := join_assignment_split n k (circuitEvaluation c x)
      have hi := circuit_evaluation_initial c x
      change (fun i => circuitEvaluation c x (inputIndex n k i)) = x at hi
      rw [hi] at hs
      exact hs
    refine ⟨r,?_⟩
    apply (observed_circuit_constraints_relation c observations _ _).mpr
    rw [he]
    exact ⟨circuit_evaluation_relation c x,hy⟩

theorem observed_circuit_qubo_encodes_pairs {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (a : Assignment (observedCircuitAuxiliaryCount c observations)) =>
        (observedCircuitQubo c observations).eval
          (joinAssignment (joinAssignment xy.1 xy.2) a))
      (fun xy => ∀ i, xy.2 i = circuitEvaluation c xy.1 (observations i)) := by
  have hc := constraint_family_encodes (observedCircuitConstraints c observations)
  refine ⟨?_,?_⟩
  · intro xy a
    change 0 ≤ (observedCircuitQubo c observations).eval
      (joinAssignment (joinAssignment xy.1 xy.2) a)
    let r : Assignment k := fun i =>
      a (inputIndex k (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) i)
    let s : Assignment (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) :=
      fun i => a (auxIndex k (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,observedCircuitQubo,existential_primary_qubo_eval,observed_circuit_state_qubo_eval]
    exact hc.nonnegative (joinAssignment (joinAssignment xy.1 r) xy.2) s
  · intro xy
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i =>
        a (inputIndex k (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) i)
      let s : Assignment (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) :=
        fun i => a (auxIndex k (constraintFamilyAuxiliaryCount (observedCircuitConstraints c observations)) i)
      have he : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← he,observedCircuitQubo,existential_primary_qubo_eval,observed_circuit_state_qubo_eval] at ha
      have hr := (hc.zero_iff _).mp ⟨s,ha⟩
      exact (observed_circuit_zero_projection c observations xy.1 xy.2).mp ⟨r,hr⟩
    · intro hy
      obtain ⟨r,hr⟩ := (observed_circuit_zero_projection c observations xy.1 xy.2).mpr hy
      obtain ⟨s,hs⟩ := (hc.zero_iff _).mpr hr
      exact ⟨joinAssignment r s,by
        rw [observedCircuitQubo,existential_primary_qubo_eval,observed_circuit_state_qubo_eval]
        exact hs⟩


theorem observed_circuit_qubo_encodes_assignments {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :
    Encodes
      (fun (z : Assignment (n+m)) (a : Assignment (observedCircuitAuxiliaryCount c observations)) =>
        (observedCircuitQubo c observations).eval (joinAssignment z a))
      (fun z => ∀ i, z (auxIndex n m i) =
        circuitEvaluation c (fun j => z (inputIndex n m j)) (observations i)) := by
  have he := observed_circuit_qubo_encodes_pairs c observations
  refine ⟨?_,?_⟩
  · intro z a
    have hn := he.nonnegative
      (fun i => z (inputIndex n m i),fun i => z (auxIndex n m i)) a
    change 0 ≤ (observedCircuitQubo c observations).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n m i))
        (fun i => z (auxIndex n m i))) a) at hn
    rw [join_assignment_split] at hn
    exact hn
  · intro z
    have hz := he.zero_iff
      (fun i => z (inputIndex n m i),fun i => z (auxIndex n m i))
    change (∃ a, (observedCircuitQubo c observations).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n m i))
        (fun i => z (auxIndex n m i))) a) = 0) ↔ _ at hz
    rw [join_assignment_split] at hz
    exact hz

def fixedCircuitOutputQubo {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) (target : Assignment m) :
    Quadratic (n+observedCircuitAuxiliaryCount c observations) :=
  restrictPrimaryQubo n m (observedCircuitAuxiliaryCount c observations) target
    (observedCircuitQubo c observations)

theorem fixed_circuit_output_encodes {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (observedCircuitAuxiliaryCount c observations)) =>
        (fixedCircuitOutputQubo c observations target).eval (joinAssignment x a))
      (fun x => ∀ i, target i = circuitEvaluation c x (observations i)) := by
  have he := restrict_primary_encodes n m (observedCircuitAuxiliaryCount c observations) target
    (observedCircuitQubo c observations) _
    (observed_circuit_qubo_encodes_assignments c observations)
  simpa only [fixedCircuitOutputQubo,joinAssignment_input,joinAssignment_aux] using he

theorem pullback_constraint_auxiliary_count {n t : Nat} (w : Fin t → Fin n)
    (cs : List (CompiledConstraint t)) :
    constraintFamilyAuxiliaryCount (cs.map (pullbackCompiledConstraint w)) =
      constraintFamilyAuxiliaryCount cs := by
  induction cs with
  | nil => rfl
  | cons q cs ih =>
    simp only [List.map_cons,constraintFamilyAuxiliaryCount,pullbackCompiledConstraint]
    rw [ih]

theorem constraint_auxiliary_count_append {n : Nat}
    (cs ds : List (CompiledConstraint n)) :
    constraintFamilyAuxiliaryCount (cs++ds) =
      constraintFamilyAuxiliaryCount cs+constraintFamilyAuxiliaryCount ds := by
  induction cs with
  | nil => simp [constraintFamilyAuxiliaryCount]
  | cons q cs ih =>
    simp only [List.cons_append,constraintFamilyAuxiliaryCount,ih]
    omega

theorem circuit_equality_auxiliary_count {n : Nat} (a b : Fin n) :
    (circuitEqualityConstraint a b).auxiliaryCount = 0 := by
  simp only [circuitEqualityConstraint,circuitGateConstraint,
    pullbackCompiledConstraint,flipCompiledConstraint]
  exact circuit_local_singleton_xor_count

theorem observed_equality_block_auxiliary_count (n m : Nat)
    (a b : Fin m → Fin n) :
    constraintFamilyAuxiliaryCount (List.ofFn (fun i => circuitEqualityConstraint (a i) (b i))) = 0 := by
  rw [constraint_family_auxiliary_count,List.map_ofFn]
  simp only [Function.comp_def,circuit_equality_auxiliary_count]
  clear a b
  induction m with
  | zero => rfl
  | succ m ih => simpa [List.ofFn_succ] using ih

theorem observed_circuit_auxiliary_count {n k m : Nat} (c : BooleanCircuit n k)
    (observations : Fin m → Fin (n+k)) :
    observedCircuitAuxiliaryCount c observations = k+circuitAuxiliaryCount c := by
  change k+constraintFamilyAuxiliaryCount
    ((circuitConstraints c).map (pullbackCompiledConstraint (inputIndex (n+k) m)) ++
      List.ofFn (fun i => circuitEqualityConstraint (auxIndex (n+k) m i)
        (inputIndex (n+k) m (observations i)))) = _
  rw [constraint_auxiliary_count_append,pullback_constraint_auxiliary_count,
    observed_equality_block_auxiliary_count,Nat.add_zero]

end CryptoQUBO
