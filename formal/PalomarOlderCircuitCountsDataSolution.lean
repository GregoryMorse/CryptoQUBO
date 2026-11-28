module
public import CryptoQUBO.OlderCircuitAuxiliaryCounts

@[expose] public section
set_option autoImplicit false
set_option Elab.async false

namespace CryptoQUBO
noncomputable section

/-- The three data fields of a compiled constraint. The certificate is a
proof about these fields. The Solution proves that this compiler computes
exactly the canonical fields, for every gate and circuit. -/
structure CircuitConstraintData (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop

def pullbackCircuitData {n k : Nat} (w : Fin k → Fin n)
    (c : CircuitConstraintData k) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))

def flipCircuitData {n : Nat} (flags : Assignment n)
    (c : CircuitConstraintData n) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)

def booleanGateData (g : BooleanGateKind) (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨booleanGateAuxiliaryCount g k, booleanGateQubo g k,
    fun z => z ⟨0, Nat.zero_lt_succ k⟩ =
      booleanGateValue g k (fun i => z i.succ)⟩

def binaryAndCircuitData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryAndQubo, fun z => z 0 = booleanGateValue .andGate 2 (fun i => z i.succ)⟩

def binaryOrCircuitData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryOrQubo, fun z => z 0 = booleanGateValue .orGate 2 (fun i => z i.succ)⟩

def localCircuitGateData (g : BooleanGateKind) (k : Nat) : CircuitConstraintData (k+1) :=
  match g,k with
  | .andGate,2 => binaryAndCircuitData
  | .orGate,2 => binaryOrCircuitData
  | g,k => booleanGateData g k

def circuitGateData {n : Nat} (output : Fin n) (g : CircuitGate n) :
    CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output g.inputWires)
    (flipCircuitData (Fin.cases false g.negations) (localCircuitGateData g.kind g.arity))

set_option bootstrap.genMatcherCode false in
/-- One data record per node of the canonical circuit compiler, in its
original order. Pullback preserves the relation and full quadratic data. -/
def compiledCircuitData {n : Nat} :
    {k : Nat} → BooleanCircuit n k → List (CircuitConstraintData (n+k))
  | _,.empty => []
  | _,.append prior g =>
    circuitGateData (Fin.last _) (liftCircuitGate g) ::
      (compiledCircuitData prior).map (pullbackCircuitData Fin.castSucc)

def circuitDataAuxiliaryCount {n : Nat} : List (CircuitConstraintData n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + circuitDataAuxiliaryCount cs

abbrev compiledCircuitDataAuxiliaries {n k : Nat} (c : BooleanCircuit n k) :=
  circuitDataAuxiliaryCount (compiledCircuitData c)

/-- Erase only the proof field of a canonical compiled constraint. -/
def compiledConstraintData {n : Nat} (c : CompiledConstraint n) : CircuitConstraintData n :=
  ⟨c.auxiliaryCount, c.qubo, c.relation⟩

private theorem boolean_gate_data_matches (g : BooleanGateKind) (k : Nat) :
    booleanGateData g k = compiledConstraintData (booleanGateConstraint g k) := rfl

/-- The data projection commutes with the canonical local dispatcher at every
arity. This includes the binary special cases and the arbitrary-arity fallback. -/
theorem local_circuit_gate_data_matches (g : BooleanGateKind) (k : Nat) :
    localCircuitGateData g k = compiledConstraintData (circuitLocalGateConstraint g k) := by
  cases g with
  | xorGate => exact boolean_gate_data_matches _ _
  | andGate =>
    rcases k with _ | _ | _ | k <;> rfl
  | orGate =>
    rcases k with _ | _ | _ | k <;> rfl

private theorem circuit_gate_data_matches {n : Nat} (output : Fin n) (g : CircuitGate n) :
    circuitGateData output g = compiledConstraintData (circuitGateConstraint output g) := by
  rw [circuitGateData, local_circuit_gate_data_matches]
  rfl

/-- Exact equality of lists, including each auxiliary count, complete QUBO,
and relation. The statement allows arbitrary gate arities and wire reuse. -/
theorem compiled_circuit_data_matches {n k : Nat} (c : BooleanCircuit n k) :
    compiledCircuitData c = (circuitConstraints c).map compiledConstraintData := by
  induction c with
  | empty => rfl
  | append prior gate ih =>
    rw [compiledCircuitData, circuitConstraints, List.map_cons, circuit_gate_data_matches, ih,
      List.map_map, List.map_map]
    rfl

private theorem circuit_data_count_matches {n : Nat} (cs : List (CompiledConstraint n)) :
    circuitDataAuxiliaryCount (cs.map compiledConstraintData) =
      constraintFamilyAuxiliaryCount cs := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [List.map_cons, circuitDataAuxiliaryCount, constraintFamilyAuxiliaryCount,
      compiledConstraintData, ih]

/-- The public data computation yields the exact auxiliary count used by
the full certified compiler for every input circuit. -/
theorem compiled_circuit_data_auxiliaries_matches {n k : Nat} (c : BooleanCircuit n k) :
    compiledCircuitDataAuxiliaries c = circuitAuxiliaryCount c := by
  exact (congrArg circuitDataAuxiliaryCount (compiled_circuit_data_matches c)).trans
    (circuit_data_count_matches _)

theorem older_binary_gate_data_auxiliary_count (kind : BooleanGateKind) :
    (localCircuitGateData kind 2).auxiliaryCount =
      BooleanGateKind.rec (motive := fun _ => Nat) 0 0 1 kind := by
  rw [local_circuit_gate_data_matches]
  cases kind <;> exact older_binary_gate_auxiliary_count _

theorem older_binary_circuit_data_auxiliary_count {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    compiledCircuitDataAuxiliaries c = olderCircuitParityNodes c := by
  rw [compiled_circuit_data_auxiliaries_matches]
  exact older_binary_circuit_auxiliary_count c binary

theorem older_binary_circuit_data_total_variables {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    (n+k)+compiledCircuitDataAuxiliaries c = n+k+olderCircuitParityNodes c := by
  rw [compiled_circuit_data_auxiliaries_matches]
  exact older_binary_circuit_total_variables c binary

end
end CryptoQUBO
