module
public import CryptoQUBO.XagSupport
public import CryptoQUBO.TailCircuit
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagParityCircuitGate {n : Nat} (support : List (Fin n)) : CircuitGate n where
  kind := .xorGate
  arity := support.length
  inputWires := support.get
  negations := fun _ => false

theorem xag_parity_circuit_gate_value {n : Nat} (support : List (Fin n))
    (z : Assignment n) :
    circuitGateValue (xagParityCircuitGate support) z = xagSupportParity support z := by
  rw [xag_support_fin_parity]
  change parity support.length
    (clauseLiteralAssignment (fun _ => false) (fun i => z (support.get i))) = _
  have hf : clauseLiteralAssignment (fun _ => false) (fun i => z (support.get i)) =
      (fun i => z (support.get i)) := by
    funext i
    simp [clauseLiteralAssignment]
  rw [hf]

def xagBinaryAndCircuitGate (n : Nat) : CircuitGate (n+2) where
  kind := .andGate
  arity := 2
  inputWires := Fin.cases (Fin.last n).castSucc (fun _ => Fin.last (n+1))
  negations := fun _ => false

theorem xag_binary_and_circuit_gate_value {n : Nat} (z : Assignment n) (a b : Bool) :
    circuitGateValue (xagBinaryAndCircuitGate n)
      (appendCircuitAssignment (appendCircuitAssignment z a) b) = (a && b) := by
  have hr : Fin.cases (Fin.last n).castSucc (fun _ => Fin.last (n+1))
      (1 : Fin 2) = Fin.last (n+1) := by rfl
  simp [circuitGateValue,xagBinaryAndCircuitGate,booleanGateValue,conjunction,
    clauseLiteralAssignment,circuit_append_prior,circuit_last_append,hr]

def xagSupportNodeCircuit {n : Nat} (g : XagSupportGate n) : BooleanCircuit n (2+1) :=
  ((BooleanCircuit.empty.append (xagParityCircuitGate g.leftSupport)).append
    (liftCircuitGate (xagParityCircuitGate g.rightSupport))).append
      (xagBinaryAndCircuitGate n)

theorem xag_support_node_circuit_output {n : Nat} (g : XagSupportGate n) (x : Assignment n) :
    circuitEvaluation (xagSupportNodeCircuit g) x (tailCircuitOutputIndex n 2 1 0) =
      xagSupportGateValue g x := by
  change circuitEvaluation (xagSupportNodeCircuit g) x (Fin.last (n+2)) = _
  simp only [xagSupportNodeCircuit,circuitEvaluation,circuit_last_append]
  rw [xag_binary_and_circuit_gate_value,lifted_circuit_gate_value,circuit_prefix_append,
    xag_parity_circuit_gate_value,xag_parity_circuit_gate_value]
  rfl

def xagSupportNodeQubo {n : Nat} (g : XagSupportGate n) :
    Quadratic ((n+1)+tailCircuitAuxiliaryCount (k:=2) (m:=1) (xagSupportNodeCircuit g)) :=
  tailCircuitQubo (k:=2) (m:=1) (xagSupportNodeCircuit g)

theorem xag_support_node_qubo_encodes_pairs {n : Nat} (g : XagSupportGate n) :
    Encodes
      (fun (xy : Assignment n × Assignment 1)
        (a : Assignment (tailCircuitAuxiliaryCount (k:=2) (m:=1) (xagSupportNodeCircuit g))) =>
        (xagSupportNodeQubo g).eval (joinAssignment (joinAssignment xy.1 xy.2) a))
      (fun xy => xy.2 0 = xagSupportGateValue g xy.1) := by
  have he := tail_circuit_qubo_encodes_pairs (k:=2) (m:=1) (xagSupportNodeCircuit g)
  refine ⟨he.nonnegative,?_⟩
  intro xy
  rw [xagSupportNodeQubo,he.zero_iff xy]
  constructor
  · intro h
    simpa only [xag_support_node_circuit_output] using h 0
  · intro h i
    have hi : i = (0 : Fin 1) := by apply Fin.ext; have hb := i.isLt; omega
    subst i
    simpa only [xag_support_node_circuit_output] using h

theorem xag_support_node_qubo_encodes_assignments {n : Nat} (g : XagSupportGate n) :
    Encodes
      (fun (z : Assignment (n+1))
        (a : Assignment (tailCircuitAuxiliaryCount (k:=2) (m:=1) (xagSupportNodeCircuit g))) =>
        (xagSupportNodeQubo g).eval (joinAssignment z a))
      (fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)) := by
  have he := xag_support_node_qubo_encodes_pairs g
  refine ⟨?_,?_⟩
  · intro z a
    have hn := he.nonnegative
      (fun i => z (inputIndex n 1 i),fun i => z (auxIndex n 1 i)) a
    change 0 ≤ (xagSupportNodeQubo g).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n 1 i))
        (fun i => z (auxIndex n 1 i))) a) at hn
    rw [join_assignment_split] at hn
    exact hn
  · intro z
    have hz := he.zero_iff
      (fun i => z (inputIndex n 1 i),fun i => z (auxIndex n 1 i))
    change (∃ a, (xagSupportNodeQubo g).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n 1 i))
        (fun i => z (auxIndex n 1 i))) a) = 0) ↔ _ at hz
    rw [join_assignment_split] at hz
    exact hz

def xagSupportNodeConstraint {n : Nat} (g : XagSupportGate n) : CompiledConstraint (n+1) where
  auxiliaryCount := tailCircuitAuxiliaryCount (k:=2) (m:=1) (xagSupportNodeCircuit g)
  qubo := xagSupportNodeQubo g
  relation := fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)
  certificate := xag_support_node_qubo_encodes_assignments g

end CryptoQUBO
