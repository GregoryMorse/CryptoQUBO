module
public import CryptoQUBO.XagCompiler
public import PalomarOlderCircuitCountsDataSolution

/-! Exact correspondence for the two gate branches used by the XAG compiler. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section

/-- The XOR branch with its canonical register width and sign on the output. -/
def xagXorData (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨xorOutputAuxiliaryCount k, xorOutputQubo k, fun z => z 0 = parity k (fun i => z i.succ)⟩

/-- The binary AND branch uses the Rosenberg quadratic with no auxiliary bits. -/
def xagAndData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryAndQubo, fun z => z 0 = conjunction 2 (fun i => z i.succ)⟩


/-- Specialization to the unnegated XOR gate wires used by XAG. The
complement compiler remains in the exact construction. -/
def xagXorPort {n k : Nat} (output : Fin n) (inputs : Fin k → Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output inputs)
    (flipCircuitData (Fin.cases false (fun _ => false)) (xagXorData k))

def xagAndPort {n : Nat} (output x y : Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output (Fin.cases x (fun _ => y)))
    (flipCircuitData (Fin.cases false (fun _ => false)) xagAndData)


theorem xag_xor_port_data_matches {n k : Nat} (output : Fin n) (inputs : Fin k → Fin n) :
    xagXorPort output inputs = compiledConstraintData
      (circuitGateConstraint output ⟨.xorGate, k, inputs, fun _ => false⟩) := rfl

theorem xag_and_port_data_matches {n : Nat} (output x y : Fin n) :
    xagAndPort output x y = compiledConstraintData
      (circuitGateConstraint output ⟨.andGate, 2, Fin.cases x (fun _ => y), fun _ => false⟩) := rfl

private theorem zero_literal_flags (k : Nat) (a : Assignment k) :
    clauseLiteralAssignment (fun _ => false) a = a := by
  funext i
  simp [clauseLiteralAssignment]


theorem xag_xor_port_encodes {n k : Nat} (output : Fin n) (inputs : Fin k → Fin n) :
    Encodes (fun (z : Assignment n) (s : Assignment (xagXorPort output inputs).auxiliaryCount) =>
      (xagXorPort output inputs).qubo.eval (joinAssignment z s))
      (fun z => z output = parity k (fun i => z (inputs i))) := by
  rw [xag_xor_port_data_matches]
  let gate : CircuitGate n := ⟨.xorGate, k, inputs, fun _ => false⟩
  let compiled := circuitGateConstraint output gate
  change Encodes (fun (z : Assignment n) (s : Assignment compiled.auxiliaryCount) =>
    compiled.qubo.eval (joinAssignment z s)) _
  refine ⟨compiled.certificate.nonnegative, fun z => (compiled.certificate.zero_iff z).trans ?_⟩
  simp only [compiled, gate, circuit_gate_constraint_relation, circuitGateValue, booleanGateValue,
    zero_literal_flags]


theorem xag_and_port_encodes {n : Nat} (output x y : Fin n) :
    Encodes (fun (z : Assignment n) (s : Assignment (xagAndPort output x y).auxiliaryCount) =>
      (xagAndPort output x y).qubo.eval (joinAssignment z s))
      (fun z => z output = (z x && z y)) := by
  rw [xag_and_port_data_matches]
  let gate : CircuitGate n := ⟨.andGate, 2, Fin.cases x (fun _ => y), fun _ => false⟩
  let compiled := circuitGateConstraint output gate
  change Encodes (fun (z : Assignment n) (s : Assignment compiled.auxiliaryCount) =>
    compiled.qubo.eval (joinAssignment z s)) _
  refine ⟨compiled.certificate.nonnegative, fun z => (compiled.certificate.zero_iff z).trans ?_⟩
  have last : Fin.cases x (fun _ : Fin 1 => y) (1 : Fin 2) = y := rfl
  simp [compiled, gate, circuit_gate_constraint_relation, circuitGateValue, booleanGateValue,
    zero_literal_flags, conjunction, last]

end
end CryptoQUBO
