module
public import CryptoQUBO.CircuitCore
public import Mathlib.Data.Fin.VecNotation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Count the existing DAG nodes, not unfolded tree occurrences. -/
def olderCircuitParityNodes {n : Nat} : {k : Nat} → BooleanCircuit n k → Nat
  | _, .empty => 0
  | _, .append prior gate => olderCircuitParityNodes prior +
      (match gate.kind with | .xorGate => 1 | _ => 0)

def OlderBinaryCircuit {n : Nat} : {k : Nat} → BooleanCircuit n k → Prop
  | _, .empty => True
  | _, .append prior gate => OlderBinaryCircuit prior ∧ gate.arity = 2

theorem older_binary_gate_auxiliary_count (kind : BooleanGateKind) :
    (circuitLocalGateConstraint kind 2).auxiliaryCount =
      (match kind with | .xorGate => 1 | _ => 0) := by
  cases kind <;> decide

theorem older_pullback_family_auxiliary_count {n m : Nat} (w : Fin n → Fin m)
    (cs : List (CompiledConstraint n)) :
    constraintFamilyAuxiliaryCount (cs.map (pullbackCompiledConstraint w)) =
      constraintFamilyAuxiliaryCount cs := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [List.map_cons, constraintFamilyAuxiliaryCount, pullbackCompiledConstraint, ih]

theorem older_binary_circuit_auxiliary_count {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    circuitAuxiliaryCount c = olderCircuitParityNodes c := by
  induction c with
  | empty => rfl
  | @append k prior gate ih =>
    obtain ⟨hp, hg⟩ := binary
    change (circuitGateConstraint (Fin.last (n+k)) (liftCircuitGate gate)).auxiliaryCount +
      constraintFamilyAuxiliaryCount ((circuitConstraints prior).map
        (pullbackCompiledConstraint Fin.castSucc)) = _
    rw [older_pullback_family_auxiliary_count]
    change (circuitLocalGateConstraint gate.kind gate.arity).auxiliaryCount +
      circuitAuxiliaryCount prior = olderCircuitParityNodes prior +
        (match gate.kind with | .xorGate => 1 | _ => 0)
    rw [hg, older_binary_gate_auxiliary_count, ih hp]
    exact Nat.add_comm _ _

theorem older_binary_circuit_total_variables {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    (n+k)+circuitAuxiliaryCount c = n+k+olderCircuitParityNodes c := by
  rw [older_binary_circuit_auxiliary_count c binary]

/-- Input/output complements of AND, in the paper's eight named-operator order.
    Gate output is coordinate0; its two existing input wires are1 and2. -/
def olderCircuitOperatorFlags : Fin 8 → Bool × Bool × Bool :=
  ![(false,false,false), (false,false,true), (true,true,true), (true,true,false),
    (false,true,false), (false,true,true), (true,false,false), (true,false,true)]

def olderCircuitOperatorValue (op : Fin 8) (a b : Bool) : Bool :=
  (![a && b, !(a && b), a || b, !(a || b), a && !b, (!a) || b,
    b && !a, (!b) || a] : Fin 8 → Bool) op

def olderCircuitOperatorConstraint (op : Fin 8) : CompiledConstraint 3 :=
  let flags := olderCircuitOperatorFlags op
  flipCompiledConstraint (Fin.cases flags.2.2 (Fin.cases flags.1 (fun _ => flags.2.1)))
    circuitBinaryAndConstraint

theorem older_eight_nonparity_gate_no_auxiliaries (op : Fin 8) :
    (olderCircuitOperatorConstraint op).auxiliaryCount = 0 := rfl

theorem older_eight_nonparity_gate_relation (op : Fin 8) (z : Assignment 3) :
    (olderCircuitOperatorConstraint op).relation z ↔
      z 0 = olderCircuitOperatorValue op (z 1) (z 2) := by
  have h : ∀ op : Fin 8, ∀ r a b : Bool,
      (Bool.xor r (olderCircuitOperatorFlags op).2.2 =
        (Bool.xor a (olderCircuitOperatorFlags op).1 &&
          Bool.xor b (olderCircuitOperatorFlags op).2.1)) ↔
        r = olderCircuitOperatorValue op a b := by decide
  change (Bool.xor (z 0) (olderCircuitOperatorFlags op).2.2 =
    (Bool.xor (z 1) (olderCircuitOperatorFlags op).1 &&
      (Bool.xor (z 2) (olderCircuitOperatorFlags op).2.1 && true))) ↔ _
  simpa only [Bool.and_true] using h op (z 0) (z 1) (z 2)

theorem older_eight_nonparity_gate_encodes (op : Fin 8) :
    Encodes
      (fun (z : Assignment 3) (s : Assignment 0) =>
        (olderCircuitOperatorConstraint op).qubo.eval (joinAssignment z s))
      (fun z => z 0 = olderCircuitOperatorValue op (z 1) (z 2)) := by
  have h := (olderCircuitOperatorConstraint op).certificate
  refine ⟨h.nonnegative, ?_⟩
  intro z
  exact (h.zero_iff z).trans (older_eight_nonparity_gate_relation op z)

/-- A bounded binary search prefix. Learning, restarts and per-node cost are
    deliberately not identified with this count. -/
inductive OlderDepthTree where
  | leaf : OlderDepthTree
  | branch : OlderDepthTree → OlderDepthTree → OlderDepthTree

def olderDepthVisits : Nat → OlderDepthTree → Nat
  | 0, _ => 0
  | _+1, .leaf => 1
  | depth+1, .branch left right => 1 + olderDepthVisits depth left + olderDepthVisits depth right

theorem older_depth_prefix_visit_bound (depth : Nat) (tree : OlderDepthTree) :
    olderDepthVisits depth tree + 1 ≤ 2^depth := by
  induction depth generalizing tree with
  | zero => simp [olderDepthVisits]
  | succ depth ih =>
    cases tree with
    | leaf =>
      have h := ih .leaf
      simp only [olderDepthVisits, Nat.pow_succ]
      omega
    | branch left right =>
      have hl := ih left
      have hr := ih right
      simp only [olderDepthVisits, Nat.pow_succ]
      omega

end CryptoQUBO
