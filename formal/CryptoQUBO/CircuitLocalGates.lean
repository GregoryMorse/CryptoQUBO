module
public import CryptoQUBO.IndexedGates
public import CryptoQUBO.Gates
public import CryptoQUBO.PairedConjunction
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def circuitBinaryAndQubo : Quadratic (3+0) :=
  termsCompile [.linear 3 0,.product 1 1 2,.product (-2) 0 1,.product (-2) 0 2]

theorem circuit_binary_and_qubo_eval (z : Assignment 3) (s : Assignment 0) :
    circuitBinaryAndQubo.eval (joinAssignment z s) = rosenberg (z 1) (z 2) (z 0) := by
  rw [circuitBinaryAndQubo,join_zero_assignment,termsCompile_correct]
  cases hr : z 0 <;> cases ha : z 1 <;> cases hb : z 2 <;>
    simp [termsEval,termEval,rosenberg,bit,hr,ha,hb]

theorem circuit_binary_and_qubo_encodes :
    Encodes
      (fun (z : Assignment 3) (s : Assignment 0) =>
        circuitBinaryAndQubo.eval (joinAssignment z s))
      (fun z => z 0 = booleanGateValue .andGate 2 (fun i => z i.succ)) := by
  refine ⟨?_,?_⟩
  · intro z s
    change 0 ≤ circuitBinaryAndQubo.eval (joinAssignment z s)
    rw [circuit_binary_and_qubo_eval]
    exact (rosenberg_correct (z 1) (z 2) (z 0)).1
  · intro z
    simp only [circuit_binary_and_qubo_eval]
    have he := (rosenberg_correct (z 1) (z 2) (z 0)).2
    constructor
    · rintro ⟨_,h⟩
      simpa [booleanGateValue,conjunction] using he.mp h
    · intro h
      refine ⟨fun _ => false,?_⟩
      apply he.mpr
      simpa [booleanGateValue,conjunction] using h

def circuitBinaryOrQubo : Quadratic (3+0) :=
  flipInputQubo 3 0 (fun _ => true) circuitBinaryAndQubo

theorem circuit_binary_or_qubo_eval (z : Assignment 3) (s : Assignment 0) :
    circuitBinaryOrQubo.eval (joinAssignment z s) = orPenalty (z 1) (z 2) (z 0) := by
  rw [circuitBinaryOrQubo,flip_input_qubo_eval,circuit_binary_and_qubo_eval]
  simp [clauseLiteralAssignment,orPenalty]

theorem circuit_binary_or_qubo_encodes :
    Encodes
      (fun (z : Assignment 3) (s : Assignment 0) =>
        circuitBinaryOrQubo.eval (joinAssignment z s))
      (fun z => z 0 = booleanGateValue .orGate 2 (fun i => z i.succ)) := by
  refine ⟨?_,?_⟩
  · intro z s
    change 0 ≤ circuitBinaryOrQubo.eval (joinAssignment z s)
    rw [circuit_binary_or_qubo_eval]
    exact (orPenalty_correct (z 1) (z 2) (z 0)).1
  · intro z
    simp only [circuit_binary_or_qubo_eval]
    have he := (orPenalty_correct (z 1) (z 2) (z 0)).2
    constructor
    · rintro ⟨_,h⟩
      simpa [booleanGateValue,disjunction] using he.mp h
    · intro h
      refine ⟨fun _ => false,?_⟩
      apply he.mpr
      simpa [booleanGateValue,disjunction] using h

def circuitBinaryAndConstraint : CompiledConstraint 3 where
  auxiliaryCount := 0
  qubo := circuitBinaryAndQubo
  relation := fun z => z 0 = booleanGateValue .andGate 2 (fun i => z i.succ)
  certificate := circuit_binary_and_qubo_encodes

def circuitBinaryOrConstraint : CompiledConstraint 3 where
  auxiliaryCount := 0
  qubo := circuitBinaryOrQubo
  relation := fun z => z 0 = booleanGateValue .orGate 2 (fun i => z i.succ)
  certificate := circuit_binary_or_qubo_encodes

def circuitLocalGateConstraint (g : BooleanGateKind) (k : Nat) : CompiledConstraint (k+1) :=
  match g,k with
  | .andGate,2 => circuitBinaryAndConstraint
  | .orGate,2 => circuitBinaryOrConstraint
  | g,k => booleanGateConstraint g k

theorem circuit_local_gate_relation (g : BooleanGateKind) (k : Nat)
    (z : Assignment (k+1)) :
    (circuitLocalGateConstraint g k).relation z ↔
      z 0 = booleanGateValue g k (fun i => z i.succ) := by
  cases g <;> cases k with
  | zero => rfl
  | succ k =>
    cases k with
    | zero => rfl
    | succ k =>
      cases k with
      | zero => rfl
      | succ k => rfl

theorem circuit_local_binary_and_count :
    (circuitLocalGateConstraint .andGate 2).auxiliaryCount = 0 := by rfl

theorem circuit_local_binary_or_count :
    (circuitLocalGateConstraint .orGate 2).auxiliaryCount = 0 := by rfl

theorem circuit_local_singleton_xor_count :
    (circuitLocalGateConstraint .xorGate 1).auxiliaryCount = 0 := by
  simp [circuitLocalGateConstraint,booleanGateConstraint,booleanGateAuxiliaryCount,
    xorOutputAuxiliaryCount,registerWidth]

end CryptoQUBO
