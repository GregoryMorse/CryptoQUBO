module
public import CryptoQUBO.OlderCircuitAuxiliaryCounts

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

set_option linter.auxLemma false in
def CircuitGenericGateCertificate : Prop :=
  ∀ (g : BooleanGateKind) (k : Nat),
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
        (booleanGateQubo g k).eval (joinAssignment z s))
      (fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
        (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) =
        booleanGateValue g k (fun i => z i.succ))

set_option linter.auxLemma false in
def booleanGateConstraintWith (certificate : CircuitGenericGateCertificate) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) where
  auxiliaryCount := booleanGateAuxiliaryCount g k
  qubo := booleanGateQubo g k
  relation := fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0) (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) = booleanGateValue g k (fun i => z i.succ)
  certificate := certificate g k

def circuitLocalGateConstraintWith
    (certificate : CircuitGenericGateCertificate) (g : BooleanGateKind) (k : Nat) : CompiledConstraint (k+1) :=
  match g,k with
  | .andGate,2 => circuitBinaryAndConstraint
  | .orGate,2 => circuitBinaryOrConstraint
  | g,k => booleanGateConstraintWith certificate g k

def circuitGateConstraintWith {n : Nat}
    (certificate : CircuitGenericGateCertificate) (output : Fin n) (g : CircuitGate n) :
    CompiledConstraint n :=
  pullbackCompiledConstraint (Fin.cases output g.inputWires)
    (flipCompiledConstraint (Fin.cases false g.negations)
      (circuitLocalGateConstraintWith certificate g.kind g.arity))

set_option bootstrap.genMatcherCode false in
def circuitConstraintsWith {n : Nat} (certificate : CircuitGenericGateCertificate) :
    {k : Nat} → BooleanCircuit n k → List (CompiledConstraint (n+k))
  | _,.empty => []
  | _,.append prior g =>
    circuitGateConstraintWith certificate (Fin.last _) (liftCircuitGate g) ::
      (circuitConstraintsWith certificate prior).map (pullbackCompiledConstraint Fin.castSucc)

abbrev circuitAuxiliaryCountWith {n k : Nat}
    (certificate : CircuitGenericGateCertificate) (c : BooleanCircuit n k) :=
  constraintFamilyAuxiliaryCount (circuitConstraintsWith certificate c)

theorem older_binary_gate_auxiliary_count_with
    (certificate : CircuitGenericGateCertificate) (kind : BooleanGateKind) :
    (circuitLocalGateConstraintWith certificate kind 2).auxiliaryCount =
      BooleanGateKind.casesOn kind 0 0 1 := by
  cases kind <;> rfl

theorem older_binary_circuit_auxiliary_count_with
    (certificate : CircuitGenericGateCertificate) {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    circuitAuxiliaryCountWith certificate c = olderCircuitParityNodes c := by
  induction c with
  | empty => rfl
  | @append k prior gate ih =>
    obtain ⟨hp, hg⟩ := binary
    change (circuitGateConstraintWith certificate (Fin.last (n+k)) (liftCircuitGate gate)).auxiliaryCount +
      constraintFamilyAuxiliaryCount ((circuitConstraintsWith certificate prior).map
        (pullbackCompiledConstraint Fin.castSucc)) = _
    rw [older_pullback_family_auxiliary_count]
    change (circuitLocalGateConstraintWith certificate gate.kind gate.arity).auxiliaryCount +
      circuitAuxiliaryCountWith certificate prior = olderCircuitParityNodes prior +
        (match gate.kind with | .xorGate => 1 | _ => 0)
    rw [hg, older_binary_gate_auxiliary_count_with certificate, ih hp]
    cases gate.kind <;> exact Nat.add_comm _ _

theorem older_binary_circuit_total_variables_with
    (certificate : CircuitGenericGateCertificate) {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    (n+k)+circuitAuxiliaryCountWith certificate c = n+k+olderCircuitParityNodes c := by
  rw [older_binary_circuit_auxiliary_count_with certificate c binary]

private theorem circuitLocalGateConstraintWith_eq (g : BooleanGateKind) (k : Nat) :
    circuitLocalGateConstraintWith boolean_gate_encodes g k = circuitLocalGateConstraint g k := by
  cases g <;> cases k with
  | zero => rfl
  | succ k =>
    cases k with
    | zero => rfl
    | succ k =>
      cases k with
      | zero => rfl
      | succ k => rfl

private theorem circuitConstraintsWith_eq {n k : Nat} (c : BooleanCircuit n k) :
    circuitConstraintsWith boolean_gate_encodes c = circuitConstraints c := by
  induction c with
  | empty => rfl
  | append prior gate ih =>
    simp only [circuitConstraintsWith, circuitConstraints, circuitGateConstraintWith,
      circuitGateConstraint, circuitLocalGateConstraintWith_eq, ih]

theorem older_binary_gate_auxiliary_count_reassembled (kind : BooleanGateKind) :
    (circuitLocalGateConstraint kind 2).auxiliaryCount =
      (match kind with | .xorGate => 1 | _ => 0) := by
  have h := older_binary_gate_auxiliary_count_with boolean_gate_encodes kind
  rw [circuitLocalGateConstraintWith_eq] at h
  cases kind <;> exact h

theorem older_binary_circuit_auxiliary_count_reassembled {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    circuitAuxiliaryCount c = olderCircuitParityNodes c := by
  have h := older_binary_circuit_auxiliary_count_with boolean_gate_encodes c binary
  simpa only [circuitAuxiliaryCountWith, circuitConstraintsWith_eq] using h

theorem older_binary_circuit_total_variables_reassembled {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    (n+k)+circuitAuxiliaryCount c = n+k+olderCircuitParityNodes c := by
  have h := older_binary_circuit_total_variables_with boolean_gate_encodes c binary
  simpa only [circuitAuxiliaryCountWith, circuitConstraintsWith_eq] using h

end CryptoQUBO
