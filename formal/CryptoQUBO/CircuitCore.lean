module
public import CryptoQUBO.CircuitLocalGates
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure CircuitGate (n : Nat) where
  kind : BooleanGateKind
  arity : Nat
  inputWires : Fin arity → Fin n
  negations : Assignment arity

def circuitGateValue {n : Nat} (g : CircuitGate n) (z : Assignment n) : Bool :=
  booleanGateValue g.kind g.arity
    (clauseLiteralAssignment g.negations (fun i => z (g.inputWires i)))

def circuitGateConstraint {n : Nat} (output : Fin n) (g : CircuitGate n) :
    CompiledConstraint n :=
  pullbackCompiledConstraint (Fin.cases output g.inputWires)
    (flipCompiledConstraint (Fin.cases false g.negations)
      (circuitLocalGateConstraint g.kind g.arity))

theorem circuit_gate_signed_assignment {n : Nat} (output : Fin n) (g : CircuitGate n)
    (z : Assignment n) :
    clauseLiteralAssignment (Fin.cases false g.negations)
      (fun i => z (Fin.cases output g.inputWires i)) =
      Fin.cases (z output)
        (clauseLiteralAssignment g.negations (fun i => z (g.inputWires i))) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [clauseLiteralAssignment]
  · rfl

theorem circuit_gate_constraint_relation {n : Nat} (output : Fin n) (g : CircuitGate n)
    (z : Assignment n) :
    (circuitGateConstraint output g).relation z ↔ z output = circuitGateValue g z := by
  change (circuitLocalGateConstraint g.kind g.arity).relation
    (clauseLiteralAssignment (Fin.cases false g.negations)
      (fun i => z (Fin.cases output g.inputWires i))) ↔ _
  rw [circuit_local_gate_relation,circuit_gate_signed_assignment]
  rfl

def appendCircuitAssignment {n : Nat} (z : Assignment n) (b : Bool) : Assignment (n+1) :=
  fun i => if h : i.val<n then z ⟨i.val,h⟩ else b

def circuitPrefixAssignment {n : Nat} (z : Assignment (n+1)) : Assignment n :=
  fun i => z i.castSucc

theorem circuit_prefix_append {n : Nat} (z : Assignment n) (b : Bool) :
    circuitPrefixAssignment (appendCircuitAssignment z b) = z := by
  funext i
  simp [circuitPrefixAssignment,appendCircuitAssignment]

theorem circuit_last_append {n : Nat} (z : Assignment n) (b : Bool) :
    appendCircuitAssignment z b (Fin.last n) = b := by
  simp [appendCircuitAssignment]

theorem circuit_append_prefix_last {n : Nat} (z : Assignment (n+1)) :
    appendCircuitAssignment (circuitPrefixAssignment z) (z (Fin.last n)) = z := by
  funext i
  by_cases hi : i.val<n
  · simp [appendCircuitAssignment,circuitPrefixAssignment,hi]
  · have he : Fin.last n = i := by
      apply Fin.ext
      have h := i.isLt
      simp only [Fin.val_last]
      omega
    simp [appendCircuitAssignment,hi,he]

theorem circuit_append_prior {n : Nat} (z : Assignment n) (b : Bool) (i : Fin n) :
    appendCircuitAssignment z b i.castSucc = z i := by
  simp [appendCircuitAssignment]

def circuitInitialAssignment (n k : Nat) (z : Assignment (n+k)) : Assignment n :=
  fun i => z (inputIndex n k i)

theorem circuit_initial_zero (n : Nat) (z : Assignment (n+0)) :
    circuitInitialAssignment n 0 z = z := by
  funext i
  rfl

theorem circuit_initial_prefix (n k : Nat) (z : Assignment (n+(k+1))) :
    circuitInitialAssignment n k (circuitPrefixAssignment z) =
      circuitInitialAssignment n (k+1) z := by
  funext i
  rfl

inductive BooleanCircuit (n : Nat) : Nat → Type where
  | empty : BooleanCircuit n 0
  | append {k : Nat} (prior : BooleanCircuit n k) (gate : CircuitGate (n+k)) :
      BooleanCircuit n (k+1)

def circuitEvaluation {n : Nat} :
    {k : Nat} → BooleanCircuit n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (circuitEvaluation prior x)
      (circuitGateValue g (circuitEvaluation prior x))

def CircuitRelation {n : Nat} :
    {k : Nat} → BooleanCircuit n k → Assignment (n+k) → Prop
  | _,.empty,_ => True
  | _,.append prior g,z =>
    CircuitRelation prior (circuitPrefixAssignment z) ∧
      z (Fin.last _) = circuitGateValue g (circuitPrefixAssignment z)

theorem circuit_evaluation_initial {n k : Nat} (c : BooleanCircuit n k) (x : Assignment n) :
    circuitInitialAssignment n k (circuitEvaluation c x) = x := by
  induction c with
  | empty => exact circuit_initial_zero n x
  | @append k prior g ih =>
    rw [← circuit_initial_prefix,circuitEvaluation,circuit_prefix_append]
    exact ih

theorem circuit_evaluation_relation {n k : Nat} (c : BooleanCircuit n k) (x : Assignment n) :
    CircuitRelation c (circuitEvaluation c x) := by
  induction c with
  | empty => trivial
  | @append k prior g ih =>
    simp only [CircuitRelation,circuitEvaluation,circuit_prefix_append,circuit_last_append]
    exact ⟨ih,True.intro⟩

theorem circuit_relation_iff_evaluation {n k : Nat} (c : BooleanCircuit n k)
    (z : Assignment (n+k)) :
    CircuitRelation c z ↔ z = circuitEvaluation c (circuitInitialAssignment n k z) := by
  induction c with
  | empty => simp [CircuitRelation,circuitEvaluation,circuit_initial_zero]
  | @append k prior g ih =>
    constructor
    · rintro ⟨hp,hl⟩
      have he := (ih (circuitPrefixAssignment z)).mp hp
      rw [circuit_initial_prefix] at he
      rw [circuitEvaluation,← he,← hl]
      exact (circuit_append_prefix_last z).symm
    · intro hz
      rw [hz]
      exact circuit_evaluation_relation (.append prior g) _

def liftCircuitGate {n : Nat} (g : CircuitGate n) : CircuitGate (n+1) where
  kind := g.kind
  arity := g.arity
  inputWires := fun i => (g.inputWires i).castSucc
  negations := g.negations

theorem lifted_circuit_gate_value {n : Nat} (g : CircuitGate n) (z : Assignment (n+1)) :
    circuitGateValue (liftCircuitGate g) z =
      circuitGateValue g (circuitPrefixAssignment z) := by
  rfl

def circuitConstraints {n : Nat} :
    {k : Nat} → BooleanCircuit n k → List (CompiledConstraint (n+k))
  | _,.empty => []
  | _,.append prior g =>
    circuitGateConstraint (Fin.last _) (liftCircuitGate g) ::
      (circuitConstraints prior).map (pullbackCompiledConstraint Fin.castSucc)

theorem lifted_constraint_family_relation {n : Nat} (cs : List (CompiledConstraint n))
    (z : Assignment (n+1)) :
    (∀ c ∈ cs.map (pullbackCompiledConstraint Fin.castSucc), c.relation z) ↔
      ∀ c ∈ cs, c.relation (circuitPrefixAssignment z) := by
  simp only [List.forall_mem_map]
  rfl

theorem circuit_constraints_relation {n k : Nat} (c : BooleanCircuit n k)
    (z : Assignment (n+k)) :
    (∀ q ∈ circuitConstraints c, q.relation z) ↔ CircuitRelation c z := by
  induction c with
  | empty => simp [circuitConstraints,CircuitRelation]
  | @append k prior g ih =>
    rw [circuitConstraints,List.forall_mem_cons,circuit_gate_constraint_relation,
      lifted_circuit_gate_value]
    have ht := lifted_constraint_family_relation (circuitConstraints prior) z
    have hi := ih (circuitPrefixAssignment z)
    constructor
    · rintro ⟨hg,hp⟩
      exact ⟨hi.mp (ht.mp hp),hg⟩
    · rintro ⟨hp,hg⟩
      exact ⟨hg,ht.mpr (hi.mpr hp)⟩

abbrev circuitAuxiliaryCount {n k : Nat} (c : BooleanCircuit n k) :=
  constraintFamilyAuxiliaryCount (circuitConstraints c)

def circuitStateQubo {n k : Nat} (c : BooleanCircuit n k) :
    Quadratic ((n+k)+circuitAuxiliaryCount c) :=
  constraintFamilyQubo (circuitConstraints c)

theorem circuit_state_qubo_encodes {n k : Nat} (c : BooleanCircuit n k) :
    Encodes
      (fun (z : Assignment (n+k)) (s : Assignment (circuitAuxiliaryCount c)) =>
        (circuitStateQubo c).eval (joinAssignment z s))
      (fun z => z = circuitEvaluation c (circuitInitialAssignment n k z)) := by
  have he := constraint_family_encodes (circuitConstraints c)
  refine ⟨he.nonnegative,?_⟩
  intro z
  exact (he.zero_iff z).trans
    ((circuit_constraints_relation c z).trans (circuit_relation_iff_evaluation c z))

end CryptoQUBO
