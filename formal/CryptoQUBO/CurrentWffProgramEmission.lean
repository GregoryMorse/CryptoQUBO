module
public import CryptoQUBO.CurrentWffRegisteredCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual source CNF rows for scalar/AND/OR definitions. The compiler skips
-- parity CNF: its relation remains a separate required metadata obligation.
def currentWffKeyNamedRows {Payload : Type} (out : String) :
    Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload) → List (List (Bool × String))
  | .inl key => currentWffScalarNamedRows out key
  | .inr (.conjunction _ inputs) => currentWffAndOrNamedRows false out inputs
  | .inr (.disjunction _ inputs) => currentWffAndOrNamedRows true out inputs
  | .inr (.parity _ _) | .inr (.negatedParity _ _) => []

def currentWffKeyDeferred {Payload : Type} (out : String)
    (key : Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) (assignment : String → Bool) : Bool :=
  match key with
  | .inr (.parity _ _) | .inr (.negatedParity _ _) =>
    decide ([assignment out] = (currentWffScalarLogicalRecipe Payload).2.2 assignment key)
  | _ => true

def currentWffEntryNamedRows {Payload : Type}
    (entry : List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) : List (List (Bool × String)) :=
  match entry.1 with
  | [out] => currentWffKeyNamedRows out entry.2
  | _ => []

def currentWffEntryDeferred {Payload : Type}
    (entry : List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
    (assignment : String → Bool) : Bool :=
  match entry.1 with
  | [out] => currentWffKeyDeferred out entry.2 assignment
  | _ => false

def currentWffProgramNamedRows {Payload : Type}
    (log : List (List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))) :=
  log.flatMap currentWffEntryNamedRows

def currentWffProgramNumericRows {Payload : Type} (vm : String → Option Nat)
    (log : List (List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))) :=
  (currentWffProgramNamedRows log).map (List.map (currentWffNumericLiteral vm))

theorem current_wff_key_named_deferred_relation {Payload : Type} (out : String)
    (key : Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) (assignment : String → Bool) :
    ((currentWffKeyNamedRows out key).all (fun row => currentWffNamedClauseTruth row assignment) = true ∧
      currentWffKeyDeferred out key assignment = true) ↔
    [assignment out] = (currentWffScalarLogicalRecipe Payload).2.2 assignment key := by
  cases key with
  | inl scalar =>
    simp only [currentWffKeyNamedRows,currentWffKeyDeferred,and_true,currentWffScalarLogicalRecipe,List.cons.injEq,and_true]
    rw [current_wff_scalar_named_rows_exact]
    exact current_wff_scalar_cnf_relation assignment out scalar
  | inr logical =>
    cases logical with
    | conjunction payload inputs =>
      simp only [currentWffKeyNamedRows,currentWffKeyDeferred,and_true,currentWffScalarLogicalRecipe,
        currentWffLogicalKeyValue,List.cons.injEq,and_true]
      rw [current_wff_and_or_named_rows_exact]
      exact current_wff_logical_emitted_relation .conjunction inputs assignment (assignment out)
    | disjunction payload inputs =>
      simp only [currentWffKeyNamedRows,currentWffKeyDeferred,and_true,currentWffScalarLogicalRecipe,
        currentWffLogicalKeyValue,List.cons.injEq,and_true]
      rw [current_wff_and_or_named_rows_exact]
      exact current_wff_logical_emitted_relation .disjunction inputs assignment (assignment out)
    | parity payload inputs => simp [currentWffKeyNamedRows,currentWffKeyDeferred]
    | negatedParity payload inputs => simp [currentWffKeyNamedRows,currentWffKeyDeferred]

theorem current_wff_key_named_rows_coverage {Payload : Type} (out : String)
    (key : Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
    (row : List (Bool × String)) (hr : row ∈ currentWffKeyNamedRows out key)
    (literal : Bool × String) (hl : literal ∈ row) :
    literal.2 = out ∨ literal.2 ∈ currentWffScalarLogicalRegisteredDeps key := by
  cases key with
  | inl scalar =>
    rcases current_wff_scalar_named_rows_inputs out scalar row hr literal hl with he | hm
    · exact Or.inl he
    · exact Or.inr (List.mem_toFinset.mpr hm)
  | inr logical =>
    cases logical with
    | conjunction payload inputs =>
      rcases current_wff_and_or_named_rows_inputs false out inputs row hr literal hl with he | hm
      · exact Or.inl he
      · exact Or.inr (List.mem_toFinset.mpr hm)
    | disjunction payload inputs =>
      rcases current_wff_and_or_named_rows_inputs true out inputs row hr literal hl with he | hm
      · exact Or.inl he
      · exact Or.inr (List.mem_toFinset.mpr hm)
    | parity payload inputs => simp [currentWffKeyNamedRows] at hr
    | negatedParity payload inputs => simp [currentWffKeyNamedRows] at hr

theorem current_wff_entry_named_deferred_relation {Payload : Type}
    (entry : List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
    (width : entry.1.length = 1) (assignment : String → Bool) :
    ((currentWffEntryNamedRows entry).all (fun row => currentWffNamedClauseTruth row assignment) = true ∧
      currentWffEntryDeferred entry assignment = true) ↔
    entry.1.map assignment = (currentWffScalarLogicalRecipe Payload).2.2 assignment entry.2 := by
  obtain ⟨outputs,key⟩ := entry
  obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp width
  exact current_wff_key_named_deferred_relation out key assignment

-- Registration is derived by the coupled run; this lemma consumes its invariant,
-- not an externally supplied successful model or numeric-index injection oracle.
theorem current_wff_registered_program_rows_covered {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) :
    ∀ row ∈ currentWffProgramNamedRows state.1.1, ∀ literal ∈ row, literal.2 ∈ state.2.1 := by
  intro row hr literal hl
  obtain ⟨entry,he,hr⟩ := List.mem_flatMap.mp hr
  have width : entry.1.length = 1 := (hi.1.1 entry.1 entry.2 he).1
  obtain ⟨outputs,key⟩ := entry
  obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp width
  rcases current_wff_key_named_rows_coverage out key row hr literal hl with hout | hin
  · exact hout ▸ (hi.2.2.2 [out] key he).1 out (by simp)
  · exact (hi.2.2.2 [out] key he).2 literal.2 hin

theorem current_wff_program_named_deferred_relation {Payload : Type}
    (log : List (List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (width : ∀ entry ∈ log, entry.1.length = 1) (assignment : String → Bool) :
    ((∀ row ∈ currentWffProgramNamedRows log, currentWffNamedClauseTruth row assignment = true) ∧
      (∀ entry ∈ log, currentWffEntryDeferred entry assignment = true)) ↔
    ∀ entry ∈ log, entry.1.map assignment = (currentWffScalarLogicalRecipe Payload).2.2 assignment entry.2 := by
  constructor
  · intro h entry he
    apply (current_wff_entry_named_deferred_relation entry (width entry he) assignment).mp
    refine ⟨List.all_eq_true.mpr ?_,h.2 entry he⟩
    intro row hr
    exact h.1 row (List.mem_flatMap.mpr ⟨entry,he,hr⟩)
  · intro h
    constructor
    · intro row hr
      obtain ⟨entry,he,hr⟩ := List.mem_flatMap.mp hr
      have ho := (current_wff_entry_named_deferred_relation entry (width entry he) assignment).mpr (h entry he)
      exact List.all_eq_true.mp ho.1 row hr
    · intro entry he
      exact ((current_wff_entry_named_deferred_relation entry (width entry he) assignment).mpr (h entry he)).2

def CurrentWffProgramNumericModel {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (numeric : Nat → Bool) : Prop :=
  (∀ row ∈ currentWffProgramNumericRows state.2.2 state.1.1, cnfSignedTruth row numeric = true) ∧
  ∀ entry ∈ state.1.1,
    currentWffEntryDeferred entry (fun wire => numeric ((state.2.2 wire).getD 0)) = true

theorem current_wff_program_numeric_rows_lift {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) (numeric : Nat → Bool) :
    (∀ row ∈ currentWffProgramNumericRows state.2.2 state.1.1, cnfSignedTruth row numeric = true) ↔
    ∀ row ∈ currentWffProgramNamedRows state.1.1,
      currentWffNamedClauseTruth row (fun wire => numeric ((state.2.2 wire).getD 0)) = true := by
  have covered := current_wff_registered_program_rows_covered state hi
  constructor
  · intro h row hr
    have hn := h (row.map (currentWffNumericLiteral state.2.2)) (List.mem_map.mpr ⟨row,hr,rfl⟩)
    rwa [current_wff_numeric_clause_lift state.2 hi.2.1 row (covered row hr) numeric] at hn
  · intro h row hr
    obtain ⟨named,hn,rfl⟩ := List.mem_map.mp hr
    rw [current_wff_numeric_clause_lift state.2 hi.2.1 named (covered named hn) numeric]
    exact h named hn

-- Reverse correspondence quantifies over EVERY numeric assignment. Deferred
-- parity metadata is retained, never represented by fictitious emitted CNF.
theorem current_wff_program_numeric_model_exact {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) (numeric : Nat → Bool) :
    CurrentWffProgramNumericModel state numeric ↔
      CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload)
        (fun wire => numeric ((state.2.2 wire).getD 0)) state.1 := by
  have width : ∀ entry ∈ state.1.1, entry.1.length = 1 := fun entry he => (hi.1.1 entry.1 entry.2 he).1
  rw [CurrentWffProgramNumericModel,current_wff_program_numeric_rows_lift state hi numeric]
  have exactRows := current_wff_program_named_deferred_relation state.1.1 width
    (fun wire => numeric ((state.2.2 wire).getD 0))
  constructor
  · intro h outputs key hm
    exact exactRows.mp h (outputs,key) hm
  · intro h
    exact exactRows.mpr (fun entry hm => h entry.1 entry.2 hm)

theorem current_wff_program_numeric_literals_nonzero {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) :
    ∀ row ∈ currentWffProgramNumericRows state.2.2 state.1.1, ∀ literal ∈ row, literal ≠ 0 := by
  intro row hr literal hl
  obtain ⟨named,hn,rfl⟩ := List.mem_map.mp hr
  exact (current_wff_numeric_clause_bridge state.2 hi.2.1 named
    (current_wff_registered_program_rows_covered state hi named hn) (fun _ => false)).1 literal hl

theorem current_wff_key_deferred_frame {Payload : Type} (out : String)
    (key : Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
    (assignment extended : String → Bool) (hout : extended out = assignment out)
    (hdeps : ∀ wire ∈ currentWffScalarLogicalRegisteredDeps key, extended wire = assignment wire) :
    currentWffKeyDeferred out key extended = currentWffKeyDeferred out key assignment := by
  cases key with
  | inl scalar => rfl
  | inr logical =>
    cases logical with
    | conjunction payload inputs => rfl
    | disjunction payload inputs => rfl
    | parity payload inputs =>
      have hvalue := current_wff_logical_key_value_local
        (CurrentWffLogicalKey.parity payload inputs) extended assignment hdeps
      simp only [currentWffKeyDeferred,currentWffScalarLogicalRecipe,hout,hvalue]
      rfl
    | negatedParity payload inputs =>
      have hvalue := current_wff_logical_key_value_local
        (CurrentWffLogicalKey.negatedParity payload inputs) extended assignment hdeps
      simp only [currentWffKeyDeferred,currentWffScalarLogicalRecipe,hout,hvalue]
      rfl

theorem current_wff_program_canonical_deferred {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) (assignment : String → Bool)
    (entry : List String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
    (he : entry ∈ state.1.1) :
    currentWffEntryDeferred entry
      (fun wire => currentWffNumericAssignment state.2.1 assignment ((state.2.2 wire).getD 0)) =
    currentWffEntryDeferred entry assignment := by
  have frame : ∀ wire ∈ state.2.1,
      currentWffNumericAssignment state.2.1 assignment ((state.2.2 wire).getD 0) = assignment wire := by
    intro wire hw
    have he : state.2.2 wire = some (state.2.1.idxOf wire+1) := by
      rw [hi.2.1.2]
      simp [currentWffVarmapLookup,hw]
    simp only [he,Option.getD_some]
    exact current_wff_varmap_numeric_assignment state.2 hi.2.1 wire _ he assignment
  have width : entry.1.length = 1 := (hi.1.1 entry.1 entry.2 he).1
  obtain ⟨outputs,key⟩ := entry
  obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp width
  change currentWffKeyDeferred out key
    (fun wire => currentWffNumericAssignment state.2.1 assignment ((state.2.2 wire).getD 0)) =
    currentWffKeyDeferred out key assignment
  apply current_wff_key_deferred_frame
  · exact frame out ((hi.2.2.2 [out] key he).1 out (by simp))
  · intro wire hw
    exact frame wire ((hi.2.2.2 [out] key he).2 wire hw)

-- Canonical encoding preserves ONE named assignment, including parity metadata,
-- while the exact theorem above separately supplies arbitrary-numeric reversal.
theorem current_wff_program_canonical_model {Payload : Type}
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state) (assignment : String → Bool) :
    CurrentWffProgramNumericModel state (currentWffNumericAssignment state.2.1 assignment) ↔
      CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload) assignment state.1 := by
  have width : ∀ entry ∈ state.1.1, entry.1.length = 1 := fun entry he => (hi.1.1 entry.1 entry.2 he).1
  have exactRows := current_wff_program_named_deferred_relation state.1.1 width assignment
  have numericRows :
      (∀ row ∈ currentWffProgramNumericRows state.2.2 state.1.1,
        cnfSignedTruth row (currentWffNumericAssignment state.2.1 assignment) = true) ↔
      ∀ row ∈ currentWffProgramNamedRows state.1.1, currentWffNamedClauseTruth row assignment = true := by
    constructor
    · intro h row hr
      have hn := h (row.map (currentWffNumericLiteral state.2.2)) (List.mem_map.mpr ⟨row,hr,rfl⟩)
      rwa [(current_wff_numeric_clause_bridge state.2 hi.2.1 row
        (current_wff_registered_program_rows_covered state hi row hr) assignment).2] at hn
    · intro h row hr
      obtain ⟨named,hn,rfl⟩ := List.mem_map.mp hr
      rw [(current_wff_numeric_clause_bridge state.2 hi.2.1 named
        (current_wff_registered_program_rows_covered state hi named hn) assignment).2]
      exact h named hn
  constructor
  · intro h outputs key hm
    apply exactRows.mp ?_ (outputs,key) hm
    refine ⟨numericRows.mp h.1,?_⟩
    intro entry he
    rw [← current_wff_program_canonical_deferred state hi assignment entry he]
    exact h.2 entry he
  · intro h
    have named := exactRows.mpr (fun entry hm => h entry.1 entry.2 hm)
    refine ⟨numericRows.mpr named.1,?_⟩
    intro entry he
    rw [current_wff_program_canonical_deferred state hi assignment entry he]
    exact named.2 entry he

theorem current_wff_scalar_logical_program_numeric_witness {Payload : Type} [DecidableEq Payload]
    (reserved : Finset String) (inputs : List (CurrentWffScalarLogicalEventInput Payload))
    (ready : CurrentWffRegisteredCacheReady (currentWffScalarLogicalRecipe Payload)
      (currentWffRegisteredCacheInitial reserved) (inputs.map currentWffScalarLogicalRegisteredEvent))
    (assignment : String → Bool) :
    let result := currentWffRegisteredCacheRun (currentWffScalarLogicalRecipe Payload)
      (currentWffRegisteredCacheInitial reserved) (inputs.map currentWffScalarLogicalRegisteredEvent)
    CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps result.2 ∧
    (∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1) ∧
    ∃ extended : String → Bool, ∃ numeric : Nat → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      numeric = currentWffNumericAssignment result.2.2.1 extended ∧
      CurrentWffProgramNumericModel result.2 numeric ∧
      CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload) extended result.2.1 ∧
      ∀ key outputs, result.2.1.2.1 key = some outputs →
        outputs.map extended = (currentWffScalarLogicalRecipe Payload).2.2 extended key := by
  obtain ⟨hi,registered,extended,frame,satisfied,_,hits⟩ :=
    current_wff_scalar_logical_registered_program reserved inputs ready assignment
  refine ⟨hi,registered,extended,currentWffNumericAssignment _ extended,frame,rfl,?_,satisfied,hits⟩
  exact (current_wff_program_canonical_model _ hi extended).mpr satisfied

end CryptoQUBO
