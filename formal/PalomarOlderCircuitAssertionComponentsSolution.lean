module
public import CryptoQUBO.CurrentCircuitTseitinQubo
import Mathlib.Tactic.Linter.AuxLemma

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section

def AssertionFlipCertificate : Prop :=
  ∀ (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (_he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation),
    Encodes
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => relation (clauseLiteralAssignment flags x))

def AssertionPullbackCertificate : Prop :=
  ∀ (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (_he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation),
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (w i)))

def AssertionFamilyCertificate : Prop :=
  ∀ {n : Nat} (cs : List (CompiledConstraint n)),
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x)

def AssertionProjectionCertificate : Prop :=
  ∀ (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (_he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation),
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r))

def AssertionOuterCertificate : Prop :=
  ∀ (n : Nat),
    Encodes
      (fun (x : Assignment n) (s : Assignment 0) =>
        (allPairedConjunctionQubo n).eval (joinAssignment x s))
      (fun x => conjunction n x = true)

set_option linter.auxLemma false in
def AssertionRowCertificate : Prop :=
  ∀ k : Nat,
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (orOutputQubo k).eval (joinAssignment z s))
      (fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
        (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) =
        disjunction k (fun i => z i.succ))

def assertionPullbackWith (pullback : AssertionPullbackCertificate) {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
  certificate := pullback n k c.auxiliaryCount w c.qubo
    c.relation c.certificate

def assertionFlipWith (flip : AssertionFlipCertificate) {n : Nat} (flags : Assignment n)
    (c : CompiledConstraint n) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)
  certificate := flip n c.auxiliaryCount flags c.qubo
    c.relation c.certificate

set_option linter.auxLemma false in
def assertionOrGateWith (row : AssertionRowCertificate) (k : Nat) : CompiledConstraint (k+1) where
  auxiliaryCount := orOutputAuxiliaryCount k
  qubo := orOutputQubo k
  relation := fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
    (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) =
    disjunction k (fun i => z i.succ)
  certificate := row k

def assertionAndWith (outer : AssertionOuterCertificate) (k : Nat) : CompiledConstraint k where
  auxiliaryCount := 0
  qubo := allPairedConjunctionQubo k
  relation := fun z => conjunction k z = true
  certificate := outer k

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)

def assertionRowWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : CompiledConstraint (n+k) :=
  assertionPullbackWith pullback (normalFormRowMap rows i)
    (assertionFlipWith flip (normalFormRowFlags rows i)
      (assertionOrGateWith row (rows i).length))

def assertionOuterWith (n k : Nat) : CompiledConstraint (n+k) :=
  assertionPullbackWith pullback (auxIndex n k) (assertionAndWith outer k)

def assertionConstraintsWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :
    List (CompiledConstraint (n+k)) :=
  assertionOuterWith pullback outer n k :: List.ofFn (assertionRowWith flip pullback row rows)

abbrev assertionTraceAuxiliaryCountWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :=
  k + constraintFamilyAuxiliaryCount (assertionConstraintsWith flip pullback outer row rows)

def assertionTraceQuboWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :
    Quadratic (n+assertionTraceAuxiliaryCountWith flip pullback outer row rows) :=
  existentialPrimaryQubo n k
    (constraintFamilyAuxiliaryCount (assertionConstraintsWith flip pullback outer row rows))
    (constraintFamilyQubo (assertionConstraintsWith flip pullback outer row rows))
end

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)

private theorem assertion_constraints_with_relation {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) (r : Assignment k) :
    (∀ c ∈ assertionConstraintsWith flip pullback outer row rows, c.relation (joinAssignment x r)) ↔
      conjunction k r = true ∧ ∀ i, r i = indexedClauseHolds (rows i) x := by
  change (∀ c ∈ assertionOuterWith pullback outer n k ::
    List.ofFn (assertionRowWith flip pullback row rows), c.relation (joinAssignment x r)) ↔ _
  rw [List.forall_mem_cons, constraint_family_of_fn_relation]
  have hout : (assertionOuterWith pullback outer n k).relation (joinAssignment x r) ↔
      conjunction k r = true := by
    change conjunction k (fun i => joinAssignment x r (auxIndex n k i)) = true ↔ _
    simp only [joinAssignment_aux]
  have hrow (i : Fin k) :
      (assertionRowWith flip pullback row rows i).relation (joinAssignment x r) ↔
      r i = indexedClauseHolds (rows i) x := by
    change
      (clauseLiteralAssignment (normalFormRowFlags rows i)
        (fun j => joinAssignment x r (normalFormRowMap rows i j))) 0 =
        disjunction (rows i).length
          (fun j => (clauseLiteralAssignment (normalFormRowFlags rows i)
            (fun t => joinAssignment x r (normalFormRowMap rows i t))) j.succ) ↔ _
    rw [normal_form_row_signed_assignment]
    rfl
  simp only [hout, hrow]

private theorem assertion_constraints_with_existence {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k, ∀ c ∈ assertionConstraintsWith flip pullback outer row rows,
      c.relation (joinAssignment x r)) ↔
      conjunction k (fun i => indexedClauseHolds (rows i) x) = true := by
  constructor
  · rintro ⟨r, hr⟩
    obtain ⟨h, eq⟩ := (assertion_constraints_with_relation flip pullback outer row rows x r).mp hr
    rwa [funext eq] at h
  · intro h
    exact ⟨_, (assertion_constraints_with_relation flip pullback outer row rows x _).mpr
      ⟨h, fun _ => rfl⟩⟩

theorem assertion_trace_with_encodes (family : AssertionFamilyCertificate)
    (projection : AssertionProjectionCertificate) {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row rows)) =>
        (assertionTraceQuboWith flip pullback outer row rows).eval (joinAssignment x a))
      (fun x => conjunction k (fun i => indexedClauseHolds (rows i) x) = true) := by
  let cs := assertionConstraintsWith flip pullback outer row rows
  have h := projection n k (constraintFamilyAuxiliaryCount cs) (constraintFamilyQubo cs)
    (fun z => ∀ c ∈ cs, c.relation z) (family cs)
  exact ⟨h.nonnegative, fun x =>
    (h.zero_iff x).trans (assertion_constraints_with_existence flip pullback outer row rows x)⟩
end

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)
variable (family : AssertionFamilyCertificate) (projection : AssertionProjectionCertificate)

include family projection in
theorem current_method_circuit_assertion_trace_encodes_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (z : Assignment (n+k))
        (s : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row
          (currentMethodCircuitAssertionRows c outputs target))) =>
        (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target)).eval
          (joinAssignment z s))
      (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i) := by
  have he := assertion_trace_with_encodes flip pullback outer row family projection
    (currentMethodCircuitAssertionRows c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro z
  exact (he.zero_iff z).trans
    (current_method_circuit_assertion_rows_relation c outputs target z)

include family projection in
theorem current_method_circuit_assertion_reconstruction_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k))
    (s : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row
      (currentMethodCircuitAssertionRows c outputs target)))
    (zero : (assertionTraceQuboWith flip pullback outer row
      (currentMethodCircuitAssertionRows c outputs target)).eval (joinAssignment z s) = 0) :
    z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
      ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i := by
  obtain ⟨relation,values⟩ :=
    (current_method_circuit_assertion_trace_encodes_with flip pullback outer row family projection c outputs target).zero_iff z |>.mp ⟨s,zero⟩
  have reconstructed := (circuit_relation_iff_evaluation c z).mp relation
  exact ⟨reconstructed,fun i => reconstructed ▸ values i⟩

def currentMethodCircuitAssertionAuxiliaryCountWith {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) : Nat :=
  k + assertionTraceAuxiliaryCountWith flip pullback outer row
    (currentMethodCircuitAssertionRows c outputs target)

def currentMethodCircuitAssertionQuboWith {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Quadratic (n+currentMethodCircuitAssertionAuxiliaryCountWith flip pullback outer row c outputs target) :=
  existentialPrimaryQubo n k
    (assertionTraceAuxiliaryCountWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))

include family projection in
theorem current_method_circuit_assertion_qubo_encodes_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (currentMethodCircuitAssertionAuxiliaryCountWith flip pullback outer row c outputs target)) =>
        (currentMethodCircuitAssertionQuboWith flip pullback outer row c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i) := by
  have he := projection n k
    (assertionTraceAuxiliaryCountWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i)
    (current_method_circuit_assertion_trace_encodes_with flip pullback outer row family projection c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro x
  exact (he.zero_iff x).trans
    (current_method_circuit_assertion_projected_relation c outputs target x)
end

theorem current_method_circuit_assertion_reconstruction_reassembled {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k))
    (s : Assignment (normalFormAuxiliaryCount .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)))
    (zero : (normalFormQubo .andGate .orGate
      (currentMethodCircuitAssertionRows c outputs target)).eval (joinAssignment z s) = 0) :
    z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
      ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i := by
  exact current_method_circuit_assertion_reconstruction_with flip_input_encodes pullback_primary_encodes all_paired_conjunction_encodes
    or_output_encodes_assignments constraint_family_encodes existential_primary_encodes c outputs target z s zero

theorem current_method_circuit_assertion_qubo_encodes_reassembled {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (currentMethodCircuitAssertionAuxiliaryCount c outputs target)) =>
        (currentMethodCircuitAssertionQubo c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i) := by
  exact current_method_circuit_assertion_qubo_encodes_with flip_input_encodes pullback_primary_encodes all_paired_conjunction_encodes
    or_output_encodes_assignments constraint_family_encodes existential_primary_encodes c outputs target


end
end CryptoQUBO
