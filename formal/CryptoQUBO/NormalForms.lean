module
public import CryptoQUBO.IndexedGates
public import CryptoQUBO.PairedConjunction
@[expose] public section
namespace CryptoQUBO

abbrev booleanAssertionAuxiliaryCount (g : BooleanGateKind) (k : Nat) : Nat :=
  match g with
  | .orGate => (k-1).log2
  | .andGate => 0
  | .xorGate => registerWidth ((k-1)/2)

def booleanAssertionQubo (g : BooleanGateKind) (k : Nat) :
    Quadratic (k+booleanAssertionAuxiliaryCount g k) :=
  match g with
  | .orGate => optimalDisjunctionQubo k
  | .andGate => allPairedConjunctionQubo k
  | .xorGate => parityBitsQubo k ((k-1)/2) 1

theorem boolean_assertion_encodes (g : BooleanGateKind) (k : Nat) :
    Encodes
      (fun (x : Assignment k) (s : Assignment (booleanAssertionAuxiliaryCount g k)) =>
        (booleanAssertionQubo g k).eval (joinAssignment x s))
      (fun x => booleanGateValue g k x = true) := by
  cases g
  · exact unit_cost_encodes _ _ (optimal_disjunction_unit_cost k)
  · exact all_paired_conjunction_encodes k
  · exact oddBitsQubo_correct k

def booleanAssertionConstraint (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k where
  auxiliaryCount := booleanAssertionAuxiliaryCount g k
  qubo := booleanAssertionQubo g k
  relation := fun x => booleanGateValue g k x = true
  certificate := boolean_assertion_encodes g k

def normalFormRowMap {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : Fin ((rows i).length+1) → Fin (n+k) :=
  Fin.cases (auxIndex n k i) (fun j => inputIndex n k ((rows i).get j).input)

def normalFormRowFlags {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : Assignment ((rows i).length+1) :=
  Fin.cases false (indexedClauseFlags (rows i))

def normalFormRowConstraint {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraint (normalFormRowMap rows i)
    (flipCompiledConstraint (normalFormRowFlags rows i)
      (booleanGateConstraint inner (rows i).length))

def normalFormRowValues {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Assignment k :=
  fun i => booleanGateValue inner (rows i).length
    (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))

theorem normal_form_row_signed_assignment {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k)
    (x : Assignment n) (r : Assignment k) :
    clauseLiteralAssignment (normalFormRowFlags rows i)
        (fun j => joinAssignment x r (normalFormRowMap rows i j)) =
      Fin.cases (r i)
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x)) := by
  funext j
  refine Fin.cases ?_ (fun t => ?_) j
  · simp [normalFormRowFlags,normalFormRowMap,clauseLiteralAssignment,joinAssignment_aux]
  · simp [normalFormRowFlags,normalFormRowMap,clauseLiteralAssignment,
      indexedClauseInput,joinAssignment_input]

theorem normal_form_row_relation {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k)
    (x : Assignment n) (r : Assignment k) :
    (normalFormRowConstraint inner rows i).relation (joinAssignment x r) ↔
      r i = normalFormRowValues inner rows x i := by
  change
    (clauseLiteralAssignment (normalFormRowFlags rows i)
      (fun j => joinAssignment x r (normalFormRowMap rows i j))) 0 =
      booleanGateValue inner (rows i).length
        (fun j => (clauseLiteralAssignment (normalFormRowFlags rows i)
          (fun t => joinAssignment x r (normalFormRowMap rows i t))) j.succ) ↔ _
  rw [normal_form_row_signed_assignment]
  rfl

def normalFormOuterConstraint (n k : Nat) (outer : BooleanGateKind) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraint (auxIndex n k) (booleanAssertionConstraint outer k)

theorem normal_form_outer_relation (n k : Nat) (outer : BooleanGateKind)
    (x : Assignment n) (r : Assignment k) :
    (normalFormOuterConstraint n k outer).relation (joinAssignment x r) ↔
      booleanGateValue outer k r = true := by
  change booleanGateValue outer k (fun i => joinAssignment x r (auxIndex n k i)) = true ↔ _
  simp only [joinAssignment_aux]

def normalFormConstraints {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) : List (CompiledConstraint (n+k)) :=
  normalFormOuterConstraint n k outer ::
    List.ofFn (normalFormRowConstraint inner rows)

theorem normal_form_constraints_relation {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) (r : Assignment k) :
    (∀ c ∈ normalFormConstraints outer inner rows, c.relation (joinAssignment x r)) ↔
      booleanGateValue outer k r = true ∧ ∀ i, r i = normalFormRowValues inner rows x i := by
  change (∀ c ∈ normalFormOuterConstraint n k outer ::
    List.ofFn (normalFormRowConstraint inner rows), c.relation (joinAssignment x r)) ↔ _
  rw [List.forall_mem_cons,constraint_family_of_fn_relation,normal_form_outer_relation]
  constructor
  · rintro ⟨ho,hr⟩
    exact ⟨ho,fun i => (normal_form_row_relation inner rows i x r).mp (hr i)⟩
  · rintro ⟨ho,hr⟩
    exact ⟨ho,fun i => (normal_form_row_relation inner rows i x r).mpr (hr i)⟩

def normalFormValue {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Bool :=
  booleanGateValue outer k (normalFormRowValues inner rows x)

theorem normal_form_existential_relation {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k, ∀ c ∈ normalFormConstraints outer inner rows,
      c.relation (joinAssignment x r)) ↔ normalFormValue outer inner rows x = true := by
  constructor
  · rintro ⟨r,hr⟩
    obtain ⟨ho,he⟩ := (normal_form_constraints_relation outer inner rows x r).mp hr
    have hfun : r = normalFormRowValues inner rows x := by
      funext i
      exact he i
    rw [hfun] at ho
    exact ho
  · intro hx
    refine ⟨normalFormRowValues inner rows x,?_⟩
    apply (normal_form_constraints_relation outer inner rows x _).mpr
    exact ⟨hx,fun _ => rfl⟩

abbrev normalFormAuxiliaryCount {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) : Nat :=
  k + constraintFamilyAuxiliaryCount (normalFormConstraints outer inner rows)

def normalFormQubo {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Quadratic (n+normalFormAuxiliaryCount outer inner rows) :=
  existentialPrimaryQubo n k
    (constraintFamilyAuxiliaryCount (normalFormConstraints outer inner rows))
    (constraintFamilyQubo (normalFormConstraints outer inner rows))

theorem normal_form_encodes {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (normalFormAuxiliaryCount outer inner rows)) =>
        (normalFormQubo outer inner rows).eval (joinAssignment x a))
      (fun x => normalFormValue outer inner rows x = true) := by
  have he := existential_primary_encodes n k
    (constraintFamilyAuxiliaryCount (normalFormConstraints outer inner rows))
    (constraintFamilyQubo (normalFormConstraints outer inner rows))
    (fun z => ∀ c ∈ normalFormConstraints outer inner rows, c.relation z)
    (constraint_family_encodes (normalFormConstraints outer inner rows))
  refine ⟨he.nonnegative,?_⟩
  intro x
  exact (he.zero_iff x).trans (normal_form_existential_relation outer inner rows x)

theorem cnf_reifier_compiler_encodes {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (normalFormAuxiliaryCount .andGate .orGate rows)) =>
        (normalFormQubo .andGate .orGate rows).eval (joinAssignment x a))
      (fun x => conjunction k (fun i => indexedClauseHolds (rows i) x) = true) :=
  normal_form_encodes .andGate .orGate rows

theorem dnf_reifier_compiler_encodes {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (normalFormAuxiliaryCount .orGate .andGate rows)) =>
        (normalFormQubo .orGate .andGate rows).eval (joinAssignment x a))
      (fun x => disjunction k (fun i =>
        conjunction (rows i).length
          (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))) = true) :=
  normal_form_encodes .orGate .andGate rows

theorem anf_reifier_compiler_encodes {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (normalFormAuxiliaryCount .xorGate .andGate rows)) =>
        (normalFormQubo .xorGate .andGate rows).eval (joinAssignment x a))
      (fun x => parity k (fun i =>
        conjunction (rows i).length
          (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))) = true) :=
  normal_form_encodes .xorGate .andGate rows

theorem empty_cnf_value {n : Nat} (rows : Fin 0 → List (IndexedClauseLiteral n))
    (x : Assignment n) : normalFormValue .andGate .orGate rows x = true := by rfl

theorem empty_dnf_value {n : Nat} (rows : Fin 0 → List (IndexedClauseLiteral n))
    (x : Assignment n) : normalFormValue .orGate .andGate rows x = false := by rfl

theorem empty_anf_value {n : Nat} (rows : Fin 0 → List (IndexedClauseLiteral n))
    (x : Assignment n) : normalFormValue .xorGate .andGate rows x = false := by rfl


theorem normal_form_auxiliary_count {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    normalFormAuxiliaryCount outer inner rows =
      k + booleanAssertionAuxiliaryCount outer k +
        (List.ofFn (fun i => booleanGateAuxiliaryCount inner (rows i).length)).sum := by
  change k + (booleanAssertionAuxiliaryCount outer k +
    constraintFamilyAuxiliaryCount (List.ofFn (normalFormRowConstraint inner rows))) = _
  rw [constraint_family_auxiliary_count]
  simp only [List.map_ofFn,Function.comp_def,normalFormRowConstraint,pullbackCompiledConstraint,
    flipCompiledConstraint,booleanGateConstraint,Nat.add_assoc]

theorem cnf_reifier_auxiliary_count {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    normalFormAuxiliaryCount .andGate .orGate rows =
      k + (List.ofFn (fun i => (rows i).length.log2)).sum := by
  rw [normal_form_auxiliary_count]
  simp [booleanAssertionAuxiliaryCount,booleanGateAuxiliaryCount,orOutputAuxiliaryCount]

theorem dnf_reifier_auxiliary_count {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    normalFormAuxiliaryCount .orGate .andGate rows =
      k + (k-1).log2 + (List.ofFn (fun i => (rows i).length.log2)).sum := by
  rw [normal_form_auxiliary_count]
  simp [booleanAssertionAuxiliaryCount,booleanGateAuxiliaryCount,orOutputAuxiliaryCount]

theorem anf_reifier_auxiliary_count {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    normalFormAuxiliaryCount .xorGate .andGate rows =
      k + registerWidth ((k-1)/2) +
        (List.ofFn (fun i => (rows i).length.log2)).sum := by
  rw [normal_form_auxiliary_count]
  simp [booleanAssertionAuxiliaryCount,booleanGateAuxiliaryCount,orOutputAuxiliaryCount]


theorem pes_reifier_compiler_encodes {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (normalFormAuxiliaryCount .andGate .xorGate rows)) =>
        (normalFormQubo .andGate .xorGate rows).eval (joinAssignment x a))
      (fun x => conjunction k (fun i =>
        parity (rows i).length
          (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))) = true) :=
  normal_form_encodes .andGate .xorGate rows

theorem pes_reifier_auxiliary_count {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    normalFormAuxiliaryCount .andGate .xorGate rows =
      k + (List.ofFn (fun i => registerWidth ((rows i).length/2))).sum := by
  rw [normal_form_auxiliary_count]
  simp [booleanAssertionAuxiliaryCount,booleanGateAuxiliaryCount,xorOutputAuxiliaryCount]

end CryptoQUBO
