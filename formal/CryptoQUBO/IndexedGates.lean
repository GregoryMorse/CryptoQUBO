module
public import CryptoQUBO.AndOutput
public import CryptoQUBO.XorOutput
public import CryptoQUBO.ConstraintFamily
@[expose] public section
namespace CryptoQUBO

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

def booleanGateValue (g : BooleanGateKind) (k : Nat) (x : Assignment k) : Bool :=
  match g with
  | .orGate => disjunction k x
  | .andGate => conjunction k x
  | .xorGate => parity k x

abbrev booleanGateAuxiliaryCount (g : BooleanGateKind) (k : Nat) : Nat :=
  match g with
  | .orGate => orOutputAuxiliaryCount k
  | .andGate => orOutputAuxiliaryCount k
  | .xorGate => xorOutputAuxiliaryCount k

def booleanGateQubo (g : BooleanGateKind) (k : Nat) :
    Quadratic ((k+1)+booleanGateAuxiliaryCount g k) :=
  match g with
  | .orGate => orOutputQubo k
  | .andGate => andOutputQubo k
  | .xorGate => xorOutputQubo k

theorem boolean_gate_encodes (g : BooleanGateKind) (k : Nat) :
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
        (booleanGateQubo g k).eval (joinAssignment z s))
      (fun z => z 0 = booleanGateValue g k (fun i => z i.succ)) := by
  cases g
  · exact or_output_encodes_assignments k
  · exact and_output_encodes_assignments k
  · exact xor_output_encodes_assignments k

def indexedGatePrimaryMap {n : Nat} (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : Fin (cs.length+1) → Fin n :=
  Fin.cases output (fun i => (cs.get i).input)

def indexedGateFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Assignment (cs.length+1) := Fin.cases false (indexedClauseFlags cs)

theorem indexed_gate_signed_assignment {n : Nat} (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) (x : Assignment n) :
    clauseLiteralAssignment (indexedGateFlags cs)
        (fun i => x (indexedGatePrimaryMap output cs i)) =
      Fin.cases (x output)
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [clauseLiteralAssignment,indexedGateFlags,indexedGatePrimaryMap]
  · rfl

def indexedGateQubo {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Quadratic (n+booleanGateAuxiliaryCount g cs.length) :=
  pullbackPrimaryQubo n (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
    (indexedGatePrimaryMap output cs)
    (flipInputQubo (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
      (indexedGateFlags cs) (booleanGateQubo g cs.length))

theorem indexed_gate_qubo_eval {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) (x : Assignment n)
    (s : Assignment (booleanGateAuxiliaryCount g cs.length)) :
    (indexedGateQubo g output cs).eval (joinAssignment x s) =
      (booleanGateQubo g cs.length).eval
        (joinAssignment
          (Fin.cases (x output)
            (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) s) := by
  rw [indexedGateQubo,pullback_primary_qubo_eval,flip_input_qubo_eval,
    indexed_gate_signed_assignment]

theorem indexed_gate_encodes {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g cs.length)) =>
        (indexedGateQubo g output cs).eval (joinAssignment x s))
      (fun x => x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) := by
  have he := boolean_gate_encodes g cs.length
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (indexedGateQubo g output cs).eval (joinAssignment x s)
    rw [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hn : 0 ≤ (booleanGateQubo g cs.length).eval (joinAssignment z s) :=
      he.nonnegative z s
    exact hn
  · intro x
    simp only [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hz := he.zero_iff z
    simpa only [z,Fin.cases_zero,Fin.cases_succ] using hz

def indexedGateConstraint {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := booleanGateAuxiliaryCount g cs.length
  qubo := indexedGateQubo g output cs
  relation := fun x => x output = booleanGateValue g cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  certificate := indexed_gate_encodes g output cs

theorem indexed_gate_constraint_relation {n : Nat} (g : BooleanGateKind)
    (output : Fin n) (cs : List (IndexedClauseLiteral n)) (x : Assignment n) :
    (indexedGateConstraint g output cs).relation x ↔
      x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) := by
  rfl


def booleanGateConstraint (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) where
  auxiliaryCount := booleanGateAuxiliaryCount g k
  qubo := booleanGateQubo g k
  relation := fun z => z 0 = booleanGateValue g k (fun i => z i.succ)
  certificate := boolean_gate_encodes g k

end CryptoQUBO
