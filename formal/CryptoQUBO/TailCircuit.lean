module
public import CryptoQUBO.CircuitCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def tailCircuitReorderWires (n k m : Nat) :
    Fin (n+(k+m)) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩

theorem tail_circuit_reorder_assignment (n k m : Nat)
    (x : Assignment n) (r : Assignment k) (y : Assignment m) :
    (fun i => joinAssignment (joinAssignment x y) r (tailCircuitReorderWires n k m i)) =
      joinAssignment x (joinAssignment r y) := by
  funext i
  by_cases h1 : i.val<n
  · have h2 : i.val<n+k := by omega
    have h3 : i.val<n+m := by omega
    simp [tailCircuitReorderWires,joinAssignment,h1,h3]
  · by_cases h2 : i.val<n+k
    · have h3 : ¬ i.val+m<n+m := by omega
      have h4 : i.val-n<k := by omega
      simp [tailCircuitReorderWires,joinAssignment,h1,h2,h3,h4]
      apply congrArg r
      apply Fin.ext
      change i.val+m-(n+m) = i.val-n
      omega
    · have h3 : i.val-k<n+m := by have hi := i.isLt; omega
      have h4 : ¬ i.val-k<n := by omega
      have h5 : ¬ i.val-n<k := by omega
      simp [tailCircuitReorderWires,joinAssignment,h1,h2,h3,h4,h5]
      apply congrArg y
      apply Fin.ext
      change i.val-k-n = i.val-n-k
      omega

def tailCircuitOutputIndex (n k m : Nat) (i : Fin m) : Fin (n+(k+m)) :=
  auxIndex n (k+m) (auxIndex k m i)

def tailCircuitInternalIndex (n k m : Nat) (i : Fin k) : Fin (n+(k+m)) :=
  auxIndex n (k+m) (inputIndex k m i)

theorem tail_circuit_state_projection {n k m : Nat} (c : BooleanCircuit n (k+m))
    (x : Assignment n) (y : Assignment m) :
    (∃ r : Assignment k, joinAssignment x (joinAssignment r y) = circuitEvaluation c x) ↔
      ∀ i, y i = circuitEvaluation c x (tailCircuitOutputIndex n k m i) := by
  constructor
  · rintro ⟨r,hr⟩ i
    have he := congrArg (fun z => z (tailCircuitOutputIndex n k m i)) hr
    simpa only [tailCircuitOutputIndex,joinAssignment_aux] using he
  · intro hy
    let r : Assignment k := fun i =>
      circuitEvaluation c x (tailCircuitInternalIndex n k m i)
    have hi := circuit_evaluation_initial c x
    have htop := join_assignment_split n (k+m) (circuitEvaluation c x)
    have hbottom := join_assignment_split k m
      (fun i => circuitEvaluation c x (auxIndex n (k+m) i))
    change (fun i => circuitEvaluation c x (inputIndex n (k+m) i)) = x at hi
    rw [hi] at htop
    have hlast : (fun i => circuitEvaluation c x (tailCircuitOutputIndex n k m i)) = y := by
      funext i
      exact (hy i).symm
    change joinAssignment r
      (fun i => circuitEvaluation c x (tailCircuitOutputIndex n k m i)) =
        (fun i => circuitEvaluation c x (auxIndex n (k+m) i)) at hbottom
    rw [hlast] at hbottom
    rw [← hbottom] at htop
    exact ⟨r,htop⟩

def tailCircuitStateQubo {n k m : Nat} (c : BooleanCircuit n (k+m)) :
    Quadratic (((n+m)+k)+circuitAuxiliaryCount c) :=
  pullbackPrimaryQubo ((n+m)+k) (n+(k+m)) (circuitAuxiliaryCount c)
    (tailCircuitReorderWires n k m) (circuitStateQubo c)

theorem tail_circuit_state_qubo_eval {n k m : Nat} (c : BooleanCircuit n (k+m))
    (x : Assignment n) (r : Assignment k) (y : Assignment m)
    (s : Assignment (circuitAuxiliaryCount c)) :
    (tailCircuitStateQubo c).eval (joinAssignment (joinAssignment (joinAssignment x y) r) s) =
      (circuitStateQubo c).eval (joinAssignment (joinAssignment x (joinAssignment r y)) s) := by
  rw [tailCircuitStateQubo,pullback_primary_qubo_eval,tail_circuit_reorder_assignment]

abbrev tailCircuitAuxiliaryCount {n k m : Nat} (c : BooleanCircuit n (k+m)) :=
  k+circuitAuxiliaryCount c

def tailCircuitQubo {n k m : Nat} (c : BooleanCircuit n (k+m)) :
    Quadratic ((n+m)+tailCircuitAuxiliaryCount c) :=
  existentialPrimaryQubo (n+m) k (circuitAuxiliaryCount c) (tailCircuitStateQubo c)

theorem tail_circuit_qubo_encodes_pairs {n k m : Nat} (c : BooleanCircuit n (k+m)) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (a : Assignment (tailCircuitAuxiliaryCount c)) =>
        (tailCircuitQubo c).eval (joinAssignment (joinAssignment xy.1 xy.2) a))
      (fun xy => ∀ i, xy.2 i =
        circuitEvaluation c xy.1 (tailCircuitOutputIndex n k m i)) := by
  have he := circuit_state_qubo_encodes c
  have hinit (x : Assignment n) (r : Assignment k) (y : Assignment m) :
      circuitInitialAssignment n (k+m) (joinAssignment x (joinAssignment r y)) = x := by
    funext i
    exact joinAssignment_input x _ i
  refine ⟨?_,?_⟩
  · intro xy a
    change 0 ≤ (tailCircuitQubo c).eval (joinAssignment (joinAssignment xy.1 xy.2) a)
    let r : Assignment k := fun i => a (inputIndex k (circuitAuxiliaryCount c) i)
    let s : Assignment (circuitAuxiliaryCount c) := fun i =>
      a (auxIndex k (circuitAuxiliaryCount c) i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,tailCircuitQubo,existential_primary_qubo_eval,tail_circuit_state_qubo_eval]
    exact he.nonnegative (joinAssignment xy.1 (joinAssignment r xy.2)) s
  · intro xy
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i => a (inputIndex k (circuitAuxiliaryCount c) i)
      let s : Assignment (circuitAuxiliaryCount c) := fun i =>
        a (auxIndex k (circuitAuxiliaryCount c) i)
      have hb : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← hb,tailCircuitQubo,existential_primary_qubo_eval,tail_circuit_state_qubo_eval] at ha
      have hr := (he.zero_iff _).mp ⟨s,ha⟩
      rw [hinit] at hr
      exact (tail_circuit_state_projection c xy.1 xy.2).mp ⟨r,hr⟩
    · intro hy
      obtain ⟨r,hr⟩ := (tail_circuit_state_projection c xy.1 xy.2).mpr hy
      have hp : joinAssignment xy.1 (joinAssignment r xy.2) =
          circuitEvaluation c (circuitInitialAssignment n (k+m)
            (joinAssignment xy.1 (joinAssignment r xy.2))) := by
        rw [hinit]
        exact hr
      obtain ⟨s,hs⟩ := (he.zero_iff _).mpr hp
      exact ⟨joinAssignment r s,by
        rw [tailCircuitQubo,existential_primary_qubo_eval,tail_circuit_state_qubo_eval]
        exact hs⟩

end CryptoQUBO
