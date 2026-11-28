module
public import CryptoQUBO.CurrentCircuitTseitinQubo
public import PalomarOlderCircuitCountsDataSolution

@[expose] public section
set_option autoImplicit false
set_option Elab.async false

namespace CryptoQUBO
noncomputable section

def assertionRowGateData (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨orOutputAuxiliaryCount k, orOutputQubo k,
    fun z => z ⟨0, Nat.zero_lt_succ k⟩ = disjunction k (fun i => z i.succ)⟩

def assertionOuterGateData (k : Nat) : CircuitConstraintData k :=
  ⟨0, allPairedConjunctionQubo k, fun z => conjunction k z = true⟩

def assertionDataRow {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : CircuitConstraintData (n+k) :=
  pullbackCircuitData (normalFormRowMap rows i)
    (flipCircuitData (normalFormRowFlags rows i) (assertionRowGateData (rows i).length))

/-- The actual outer constraint and all row constraints, in their original order. -/
def assertionDataConstraints {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) : List (CircuitConstraintData (n+k)) :=
  pullbackCircuitData (auxIndex n k) (assertionOuterGateData k) ::
    List.ofFn (assertionDataRow rows)

def assertionDataFamilyPrepend {n : Nat} (c : CircuitConstraintData n)
    (tail : Σ a : Nat, List (QTerm (n+a))) : Σ a : Nat, List (QTerm (n+a)) :=
  ⟨c.auxiliaryCount + tail.1,
    reindexTerms (familyLeftWires n c.auxiliaryCount tail.1) (quadraticTermList c.qubo) ++
    reindexTerms (familyTailWires n c.auxiliaryCount tail.1) tail.2⟩

def assertionDataFamily {n : Nat} (cs : List (CircuitConstraintData n)) :
    Σ a : Nat, List (QTerm (n+a)) :=
  cs.foldr assertionDataFamilyPrepend ⟨0, []⟩

def assertionDataProject (n k : Nat) (trace : Σ a : Nat, Quadratic ((n+k)+a)) :
    Σ a : Nat, Quadratic (n+a) :=
  ⟨k + trace.1, existentialPrimaryQubo n k trace.1 trace.2⟩

def assertionDataTrace {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) : Σ a : Nat, Quadratic (n+a) :=
  let family := assertionDataFamily (assertionDataConstraints rows)
  assertionDataProject n k ⟨family.1, termsCompile family.2⟩

def assertionDataEnergy {n : Nat} (q : Σ a : Nat, Quadratic (n+a))
    (x : Assignment n) (s : Assignment q.1) : Int :=
  q.2.eval (joinAssignment x s)

def AssertionDataCnfChecked : Prop :=
  ∀ {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)),
    Encodes (assertionDataEnergy (assertionDataTrace rows))
      (fun x => conjunction k (fun i => indexedClauseHolds (rows i) x) = true)

def AssertionDataProjectionChecked : Prop :=
  ∀ (n k : Nat) (trace : Σ a : Nat, Quadratic ((n+k)+a)) (rel : Assignment (n+k) → Prop),
    Encodes (assertionDataEnergy trace) rel →
      Encodes (assertionDataEnergy (assertionDataProject n k trace))
        (fun x => ∃ r : Assignment k, rel (joinAssignment x r))

def assertionDataReconstructionAt {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m)
    (trace : Σ a : Nat, Quadratic ((n+k)+a)) : Prop :=
  ∀ (z : Assignment (n+k)) (s : Assignment trace.1),
    assertionDataEnergy trace z s = 0 →
      z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
        ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i

def AssertionDataReconstruction : Prop :=
  ∀ {n k m : Nat} (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
      (target : Assignment m),
    assertionDataReconstructionAt c outputs target
      (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target))

def AssertionDataProjectedEncoding : Prop :=
  ∀ {n k m : Nat} (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
      (target : Assignment m),
    Encodes (assertionDataEnergy (assertionDataProject n k
      (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target))))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i)

theorem assertion_data_trace_encodes (cnf : AssertionDataCnfChecked) {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes (assertionDataEnergy (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target)))
      (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i) := by
  have enc := cnf (currentMethodCircuitAssertionRows c outputs target)
  exact ⟨enc.nonnegative, fun z => (enc.zero_iff z).trans
    (current_method_circuit_assertion_rows_relation c outputs target z)⟩

theorem assertion_data_reconstruction_from_cnf (cnf : AssertionDataCnfChecked) :
    AssertionDataReconstruction := by
  intro n k m c outputs target z s zero
  obtain ⟨relation, values⟩ :=
    ((assertion_data_trace_encodes cnf c outputs target).zero_iff z).mp ⟨s, zero⟩
  have reconstructed := (circuit_relation_iff_evaluation c z).mp relation
  exact ⟨reconstructed, fun i => reconstructed ▸ values i⟩

theorem assertion_data_encoding_from_cnf (cnf : AssertionDataCnfChecked)
    (projection : AssertionDataProjectionChecked) : AssertionDataProjectedEncoding := by
  intro n k m c outputs target
  have enc := projection n k (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target))
    (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i)
    (assertion_data_trace_encodes cnf c outputs target)
  exact ⟨enc.nonnegative, fun x => (enc.zero_iff x).trans
    (current_method_circuit_assertion_projected_relation c outputs target x)⟩

private theorem assertion_data_constraints_match {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    assertionDataConstraints rows =
      (normalFormConstraints .andGate .orGate rows).map compiledConstraintData := by
  simp only [normalFormConstraints, List.map_cons, List.map_ofFn, Function.comp_def]
  rfl

private theorem assertion_data_family_matches {n : Nat} (cs : List (CompiledConstraint n)) :
    assertionDataFamily (cs.map compiledConstraintData) =
      ⟨constraintFamilyAuxiliaryCount cs, constraintFamilyTerms cs⟩ := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    change assertionDataFamilyPrepend (compiledConstraintData c)
      (assertionDataFamily (cs.map compiledConstraintData)) = _
    rw [ih]
    rfl

/-- The complete compiled trace, with its dependent integer QUBO dimension. -/
theorem assertion_data_trace_matches {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    assertionDataTrace rows =
      ⟨normalFormAuxiliaryCount .andGate .orGate rows,
        normalFormQubo .andGate .orGate rows⟩ := by
  rw [assertionDataTrace, assertion_data_constraints_match, assertion_data_family_matches]
  rfl

theorem assertion_data_projected_matches {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    assertionDataProject n k (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target)) =
      ⟨currentMethodCircuitAssertionAuxiliaryCount c outputs target,
        currentMethodCircuitAssertionQubo c outputs target⟩ :=
  congrArg (assertionDataProject n k) (assertion_data_trace_matches _)

theorem assertion_data_cnf_checked : AssertionDataCnfChecked := by
  intro n k rows
  rw [assertion_data_trace_matches]
  exact cnf_reifier_compiler_encodes rows

theorem assertion_data_projection_checked : AssertionDataProjectionChecked := by
  intro n k trace rel enc
  rcases trace with ⟨a, q⟩
  exact existential_primary_encodes n k a q rel enc

/-- This proof has no added hypotheses. The equality transports the original
dependent auxiliary dimension as well as every coefficient. -/
theorem assertion_data_reconstruction_exact {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) (z : Assignment (n+k))
    (s : Assignment (normalFormAuxiliaryCount .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)))
    (zero : (normalFormQubo .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)).eval (joinAssignment z s) = 0) :
    z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
      ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i := by
  have checked := assertion_data_reconstruction_from_cnf assertion_data_cnf_checked c outputs target
  change assertionDataReconstructionAt c outputs target
    (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target)) at checked
  rw [assertion_data_trace_matches] at checked
  exact checked z s zero

theorem assertion_data_encoding_exact {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (currentMethodCircuitAssertionAuxiliaryCount c outputs target)) =>
        (currentMethodCircuitAssertionQubo c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i) := by
  have checked := assertion_data_encoding_from_cnf assertion_data_cnf_checked
    assertion_data_projection_checked c outputs target
  change Encodes (assertionDataEnergy (assertionDataProject n k
    (assertionDataTrace (currentMethodCircuitAssertionRows c outputs target)))) _ at checked
  rw [assertion_data_projected_matches] at checked
  exact checked

end
end CryptoQUBO
