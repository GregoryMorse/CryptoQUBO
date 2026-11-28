module
public import CryptoQUBO.CircuitCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure DataflowGate (n : Nat) where
  arity : Nat
  inputWires : Fin arity → Fin n
  value : Assignment arity → Bool

def dataflowGateValue {n : Nat} (g : DataflowGate n) (z : Assignment n) : Bool :=
  g.value (fun i => z (g.inputWires i))

inductive BooleanDataflow (n : Nat) : Nat → Type where
  | empty : BooleanDataflow n 0
  | append {k : Nat} (prior : BooleanDataflow n k) (gate : DataflowGate (n+k)) :
      BooleanDataflow n (k+1)

def dataflowEvaluation {n : Nat} :
    {k : Nat} → BooleanDataflow n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (dataflowEvaluation prior x)
      (dataflowGateValue g (dataflowEvaluation prior x))

def DataflowRelation {n : Nat} :
    {k : Nat} → BooleanDataflow n k → Assignment (n+k) → Prop
  | _,.empty,_ => True
  | _,.append prior g,z =>
    DataflowRelation prior (circuitPrefixAssignment z) ∧
      z (Fin.last _) = dataflowGateValue g (circuitPrefixAssignment z)

theorem dataflow_evaluation_initial {n k : Nat} (c : BooleanDataflow n k)
    (x : Assignment n) :
    circuitInitialAssignment n k (dataflowEvaluation c x)=x := by
  induction c with
  | empty => exact circuit_initial_zero n x
  | @append k prior g ih =>
    rw [← circuit_initial_prefix,dataflowEvaluation,circuit_prefix_append]
    exact ih

theorem dataflow_evaluation_relation {n k : Nat} (c : BooleanDataflow n k)
    (x : Assignment n) : DataflowRelation c (dataflowEvaluation c x) := by
  induction c with
  | empty => trivial
  | @append k prior g ih =>
    simp only [DataflowRelation,dataflowEvaluation,circuit_prefix_append,circuit_last_append]
    exact ⟨ih,True.intro⟩

theorem dataflow_relation_iff_evaluation {n k : Nat} (c : BooleanDataflow n k)
    (z : Assignment (n+k)) :
    DataflowRelation c z ↔ z=dataflowEvaluation c (circuitInitialAssignment n k z) := by
  induction c with
  | empty => simp [DataflowRelation,dataflowEvaluation,circuit_initial_zero]
  | @append k prior g ih =>
    constructor
    · rintro ⟨hp,hl⟩
      have he := (ih (circuitPrefixAssignment z)).mp hp
      rw [circuit_initial_prefix] at he
      rw [dataflowEvaluation,← he,← hl]
      exact (circuit_append_prefix_last z).symm
    · intro hz
      rw [hz]
      exact dataflow_evaluation_relation (.append prior g) _

theorem dataflow_relation_unique {n k : Nat} (c : BooleanDataflow n k)
    (z w : Assignment (n+k)) (hz : DataflowRelation c z) (hw : DataflowRelation c w)
    (hi : circuitInitialAssignment n k z=circuitInitialAssignment n k w) : z=w := by
  rw [(dataflow_relation_iff_evaluation c z).mp hz,
    (dataflow_relation_iff_evaluation c w).mp hw,hi]
end CryptoQUBO
