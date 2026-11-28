module
public import CryptoQUBO.CurrentCircuitMethodSource
public import CryptoQUBO.NormalForms
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual finite gate-clause traversal followed by the requested output units.
Outputs may repeat, including with contradictory target values. -/
def currentMethodCircuitAssertionClauses {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    List (List (IndexedClauseLiteral (n+k))) :=
  currentMethodCircuitClauses c ++ List.ofFn (fun i => [⟨outputs i, !(target i)⟩])

def currentMethodCircuitAssertionRows {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Fin (currentMethodCircuitAssertionClauses c outputs target).length →
      List (IndexedClauseLiteral (n+k)) :=
  (currentMethodCircuitAssertionClauses c outputs target).get

theorem current_method_output_unit_clause {n : Nat} (wire : Fin n)
    (value : Bool) (z : Assignment n) :
    indexedClauseHolds [⟨wire,!value⟩] z = true ↔ z wire = value := by
  rw [indexed_clause_holds_iff]
  simp only [List.mem_singleton,exists_eq_left]
  cases value <;> cases z wire <;> decide

theorem current_method_circuit_assertion_clauses_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k)) :
    (∀ row ∈ currentMethodCircuitAssertionClauses c outputs target,
      indexedClauseHolds row z = true) ↔
      CircuitRelation c z ∧ ∀ i, z (outputs i) = target i := by
  simp only [currentMethodCircuitAssertionClauses,List.forall_mem_append,
    current_method_full_Tseitin_CNF,List.mem_ofFn]
  constructor
  · rintro ⟨hc,ho⟩
    exact ⟨hc,fun i => (current_method_output_unit_clause _ _ _).mp (ho _ ⟨i,rfl⟩)⟩
  · rintro ⟨hc,ho⟩
    refine ⟨hc,?_⟩
    rintro row ⟨i,rfl⟩
    exact (current_method_output_unit_clause _ _ _).mpr (ho i)

theorem current_method_circuit_assertion_rows_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k)) :
    conjunction (currentMethodCircuitAssertionClauses c outputs target).length
      (fun i => indexedClauseHolds (currentMethodCircuitAssertionRows c outputs target i) z) = true ↔
      CircuitRelation c z ∧ ∀ i, z (outputs i) = target i := by
  rw [conjunction_true_iff_all]
  constructor
  · intro h
    apply (current_method_circuit_assertion_clauses_relation c outputs target z).mp
    intro row member
    obtain ⟨i,rfl⟩ := List.mem_iff_get.mp member
    exact h i
  · intro h i
    exact (current_method_circuit_assertion_clauses_relation c outputs target z).mpr h _
      (List.get_mem _ i)

theorem current_method_circuit_assertion_trace_encodes {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (z : Assignment (n+k))
        (s : Assignment (normalFormAuxiliaryCount .andGate .orGate
          (currentMethodCircuitAssertionRows c outputs target))) =>
        (normalFormQubo .andGate .orGate (currentMethodCircuitAssertionRows c outputs target)).eval
          (joinAssignment z s))
      (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i) := by
  have he := cnf_reifier_compiler_encodes (currentMethodCircuitAssertionRows c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro z
  exact (he.zero_iff z).trans
    (current_method_circuit_assertion_rows_relation c outputs target z)

theorem current_method_circuit_assertion_reconstruction {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k))
    (s : Assignment (normalFormAuxiliaryCount .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)))
    (zero : (normalFormQubo .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)).eval (joinAssignment z s) = 0) :
    z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
      ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i := by
  obtain ⟨relation,values⟩ :=
    (current_method_circuit_assertion_trace_encodes c outputs target).zero_iff z |>.mp ⟨s,zero⟩
  have reconstructed := (circuit_relation_iff_evaluation c z).mp relation
  exact ⟨reconstructed,fun i => reconstructed ▸ values i⟩

def currentMethodCircuitAssertionAuxiliaryCount {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) : Nat :=
  k + normalFormAuxiliaryCount .andGate .orGate
    (currentMethodCircuitAssertionRows c outputs target)

def currentMethodCircuitAssertionQubo {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Quadratic (n+currentMethodCircuitAssertionAuxiliaryCount c outputs target) :=
  existentialPrimaryQubo n k
    (normalFormAuxiliaryCount .andGate .orGate (currentMethodCircuitAssertionRows c outputs target))
    (normalFormQubo .andGate .orGate (currentMethodCircuitAssertionRows c outputs target))

theorem current_method_circuit_assertion_projected_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (x : Assignment n) :
    (∃ r : Assignment k, CircuitRelation c (joinAssignment x r) ∧
      ∀ i, joinAssignment x r (outputs i) = target i) ↔
      ∀ i, circuitEvaluation c x (outputs i) = target i := by
  have initial (r : Assignment k) :
      circuitInitialAssignment n k (joinAssignment x r) = x := by
    funext i
    exact joinAssignment_input x r i
  constructor
  · rintro ⟨r,relation,values⟩
    have reconstructed := (circuit_relation_iff_evaluation c (joinAssignment x r)).mp relation
    rw [initial] at reconstructed
    intro i
    rw [←reconstructed]
    exact values i
  · intro values
    let r : Assignment k := fun i => circuitEvaluation c x (auxIndex n k i)
    have joined : joinAssignment x r = circuitEvaluation c x := by
      have split := join_assignment_split n k (circuitEvaluation c x)
      change joinAssignment (circuitInitialAssignment n k (circuitEvaluation c x)) r = _ at split
      rw [circuit_evaluation_initial] at split
      exact split
    exact ⟨r,joined ▸ circuit_evaluation_relation c x,fun i => joined ▸ values i⟩

theorem current_method_circuit_assertion_qubo_encodes {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (currentMethodCircuitAssertionAuxiliaryCount c outputs target)) =>
        (currentMethodCircuitAssertionQubo c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i) := by
  have he := existential_primary_encodes n k
    (normalFormAuxiliaryCount .andGate .orGate (currentMethodCircuitAssertionRows c outputs target))
    (normalFormQubo .andGate .orGate (currentMethodCircuitAssertionRows c outputs target))
    (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i)
    (current_method_circuit_assertion_trace_encodes c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro x
  exact (he.zero_iff x).trans
    (current_method_circuit_assertion_projected_relation c outputs target x)

theorem current_method_circuit_assertion_auxiliary_count {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    currentMethodCircuitAssertionAuxiliaryCount c outputs target =
      k + (currentMethodCircuitAssertionClauses c outputs target).length +
        (List.ofFn (fun i => (currentMethodCircuitAssertionRows c outputs target i).length.log2)).sum := by
  unfold currentMethodCircuitAssertionAuxiliaryCount
  rw [cnf_reifier_auxiliary_count,Nat.add_assoc]

end CryptoQUBO
