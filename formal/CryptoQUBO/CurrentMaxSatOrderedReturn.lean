module
public import CryptoQUBO.CurrentMaxSatNormalizerExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- Actual long-row order: iterate local.items(), then add weight*constant.
The local key list is its already derived insertion order. -/
def cnfMaxSatOrderedWeightedEvents (emitted : PesNamedSparseState String)
    (weight : Int) (keys : List (String × String)) : List (PesNamedEmissionEvent String) :=
  keys.map (fun key => .inr (weight * (emitted.entries key).getD 0,key.1,key.2)) ++
    [.inl (weight * emitted.offset)]

def cnfMaxSatOrderedRowEvents {N : Nat} (names : Fin N → String)
    (row : CnfMaxSatPreparedClause N) : List (PesNamedEmissionEvent String) :=
  let ⟨n,flags,inputs,aux,weight,keys⟩ := row
  if n = 0 then [.inl weight]
  else if h : n = 1 then
    cnfMaxSatUnaryEvents (flags ⟨0,by omega⟩) (names (inputs ⟨0,by omega⟩)) weight
  else cnfMaxSatOrderedWeightedEvents
    (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys

/-- Literal labels and allocated auxiliaries before any physical-index codec. -/
def cnfMaxSatOrderedRecordedEvents (record : (List String × Int) × CnfMaxSatFreshRow) :
    List (PesNamedEmissionEvent String) :=
  let ⟨n,flags,wires,weight⟩ := record.2
  if n = 0 then [.inl weight]
  else if h : n = 1 then
    cnfMaxSatUnaryEvents (flags ⟨0,by omega⟩) (wires ⟨0,by omega⟩) weight
  else cnfMaxSatOrderedWeightedEvents
    (cnfMaxSatLocalStore flags wires (cnfMaxSatFreshAux record.1 ⟨n,flags,wires,weight⟩)) weight
    (cnfMaxSatLocalDictionaryKeys flags wires (cnfMaxSatFreshAux record.1 ⟨n,flags,wires,weight⟩))

def cnfMaxSatOrderedRun {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String × List (String × String)) :
    PesNamedSparseState String × List (String × String) :=
  rows.foldl (fun state row => pesNamedDictionaryRun state (cnfMaxSatOrderedRowEvents names row)) initial

/-- One interleaved caller loop: allocate this row's names, append its actual
count records, update the global ordered dictionary/offset, then continue.
Metadata is a list because accepted global freshness makes all its keys unique.
No hash, arbitrary-object or external-iterator boundary is asserted here. -/
def cnfMaxSatOrderedCaller : (List String × Int) → List CnfMaxSatFreshRow →
    (PesNamedSparseState String × List (String × String)) →
    List (String × PesCallerCountMetadata) →
    (List String × Int) × (PesNamedSparseState String × List (String × String)) ×
      List (String × PesCallerCountMetadata)
  | cursor,[],initial,metadata => (cursor,initial,metadata)
  | cursor,row::rest,initial,metadata =>
      cnfMaxSatOrderedCaller (cnfMaxSatFreshNext cursor row) rest
        (pesNamedDictionaryRun initial (cnfMaxSatOrderedRecordedEvents (cursor,row)))
        (metadata ++ cnfMaxSatFreshMetadata cursor [row])

/-- The returned Python tuple, with a finite ordered partial-dictionary model
for its first field. Its source boundary remains the validated finite views. -/
def CnfMaxSatOrderedOutput : Type :=
  (((String × String) → Option Int) × List (String × String)) × Int ×
    List (Nat × String) × List (String × PesCallerCountMetadata)

def cnfMaxSatOrderedReturn (primary : List (Nat × String)) (rows : List (List Int × Int))
    (reserved : List String) : CnfMaxSatOrderedOutput :=
  let normalized := cnfMaxSatSourceNormalize rows
  let labeled := cnfMaxSatLabeledRows primary normalized
  let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
  let returned := cnfMaxSatOrderedCaller cursor labeled (cnfMaxSatEmptyStore,[]) []
  ((returned.2.1.1.entries,returned.2.1.2),returned.2.1.1.offset,primary,returned.2.2)

theorem current_cnf_maxsat_ordered_weighted_events (initial emitted : PesNamedSparseState String)
    (weight : Int) (keys : List (String × String)) :
    pesNamedEmissionEventRun initial (cnfMaxSatOrderedWeightedEvents emitted weight keys) =
      cnfMaxSatWeightedMerge initial emitted weight keys := by
  induction keys generalizing initial with
  | nil => rfl
  | cons key rest ih =>
      change pesNamedEmissionEventRun
        (pesNamedEmissionEventStep initial (.inr (weight * (emitted.entries key).getD 0,key.1,key.2)))
        (cnfMaxSatOrderedWeightedEvents emitted weight rest) = _
      rw [ih]
      rfl

theorem current_cnf_maxsat_ordered_row_events {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (row : CnfMaxSatPreparedClause N) :
    pesNamedEmissionEventRun initial (cnfMaxSatOrderedRowEvents names row) =
      cnfMaxSatPreparedStep names initial row := by
  rcases row with ⟨n,flags,inputs,aux,weight,keys⟩
  by_cases empty : n = 0
  · simp only [cnfMaxSatOrderedRowEvents,cnfMaxSatPreparedStep,empty,ite_true]
  · by_cases unary : n = 1
    · subst n
      rfl
    · simp only [cnfMaxSatOrderedRowEvents,cnfMaxSatPreparedStep,empty,unary,
        ite_false,↓reduceDIte]
      exact current_cnf_maxsat_ordered_weighted_events initial _ weight keys

theorem current_cnf_maxsat_ordered_run_state {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String × List (String × String)) :
    (cnfMaxSatOrderedRun names rows initial).1 = cnfMaxSatPreparedRun names rows initial.1 := by
  induction rows generalizing initial with
  | nil => rfl
  | cons row rest ih =>
      change (cnfMaxSatOrderedRun names rest
        (pesNamedDictionaryRun initial (cnfMaxSatOrderedRowEvents names row))).1 = _
      rw [ih,current_pes_named_dictionary_run_state,current_cnf_maxsat_ordered_row_events]
      rfl

theorem current_cnf_maxsat_ordered_run_valid {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String × List (String × String))
    (valid : pesNamedDictionaryValid initial.1.entries initial.2) :
    pesNamedDictionaryValid (cnfMaxSatOrderedRun names rows initial).1.entries
      (cnfMaxSatOrderedRun names rows initial).2 := by
  induction rows generalizing initial with
  | nil => exact valid
  | cons row rest ih =>
      exact ih (pesNamedDictionaryRun initial (cnfMaxSatOrderedRowEvents names row))
        (current_pes_named_dictionary_run_valid initial _ valid)

theorem current_cnf_maxsat_ordered_caller_factored (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow)
    (initial : PesNamedSparseState String × List (String × String))
    (metadata : List (String × PesCallerCountMetadata)) :
    cnfMaxSatOrderedCaller cursor rows initial metadata =
      (cnfMaxSatFreshTerminal cursor rows,
        (cnfMaxSatFreshAllocated cursor rows).foldl
          (fun state record => pesNamedDictionaryRun state (cnfMaxSatOrderedRecordedEvents record)) initial,
        metadata ++ cnfMaxSatFreshMetadata cursor rows) := by
  induction rows generalizing cursor initial metadata with
  | nil => simp [cnfMaxSatOrderedCaller,cnfMaxSatFreshTerminal,
      cnfMaxSatFreshAllocated,cnfMaxSatFreshMetadata]
  | cons row rest ih =>
      rw [cnfMaxSatOrderedCaller,ih]
      simp only [cnfMaxSatFreshTerminal,cnfMaxSatFreshAllocated,List.foldl_cons,
        cnfMaxSatFreshMetadata,List.append_nil,List.append_assoc]

theorem current_cnf_maxsat_ordered_caller_valid (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow)
    (initial : PesNamedSparseState String × List (String × String))
    (metadata : List (String × PesCallerCountMetadata))
    (valid : pesNamedDictionaryValid initial.1.entries initial.2) :
    pesNamedDictionaryValid (cnfMaxSatOrderedCaller cursor rows initial metadata).2.1.1.entries
      (cnfMaxSatOrderedCaller cursor rows initial metadata).2.1.2 := by
  induction rows generalizing cursor initial metadata with
  | nil => exact valid
  | cons row rest ih =>
      exact ih (cnfMaxSatFreshNext cursor row)
        (pesNamedDictionaryRun initial (cnfMaxSatOrderedRecordedEvents (cursor,row)))
        (metadata ++ cnfMaxSatFreshMetadata cursor [row])
        (current_pes_named_dictionary_run_valid initial _ valid)

theorem current_cnf_maxsat_ordered_packet_events (primary : List String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow)
    (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record ∈ cnfMaxSatFreshAllocated cursor rows) :
    cnfMaxSatOrderedRecordedEvents record =
      cnfMaxSatOrderedRowEvents (cnfMaxSatSourceNames primary cursor rows)
        (cnfMaxSatSourcePacket primary cursor rows ready record member) := by
  rcases record with ⟨recordCursor,n,flags,wires,weight⟩
  simp only [cnfMaxSatOrderedRowEvents,cnfMaxSatSourcePacket,cnfMaxSatDictionaryPreparedRow]
  simp_rw [current_cnf_maxsat_source_input_index,current_cnf_maxsat_source_aux_index]
  rfl

theorem current_cnf_maxsat_ordered_recorded_run (primary : List String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow)
    (ready : CnfMaxSatSourceInputs primary rows)
    (initial : PesNamedSparseState String × List (String × String)) :
    (cnfMaxSatFreshAllocated cursor rows).foldl
      (fun state record => pesNamedDictionaryRun state (cnfMaxSatOrderedRecordedEvents record)) initial =
    cnfMaxSatOrderedRun (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) initial := by
  unfold cnfMaxSatOrderedRun cnfMaxSatSourcePackets
  rw [List.foldl_map]
  simp_rw [←current_cnf_maxsat_ordered_packet_events primary cursor rows ready]
  have erased : (cnfMaxSatFreshAllocated cursor rows).attach.map Subtype.val =
      cnfMaxSatFreshAllocated cursor rows := List.attach_map_subtype_val _
  calc
    _ = ((cnfMaxSatFreshAllocated cursor rows).attach.map Subtype.val).foldl
        (fun state record => pesNamedDictionaryRun state (cnfMaxSatOrderedRecordedEvents record)) initial :=
      congrArg (fun records => records.foldl
        (fun state record => pesNamedDictionaryRun state (cnfMaxSatOrderedRecordedEvents record)) initial) erased.symm
    _ = _ := by rw [List.foldl_map]

theorem current_cnf_maxsat_ordered_caller_store (primary : List String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow)
    (ready : CnfMaxSatSourceInputs primary rows)
    (initial : PesNamedSparseState String × List (String × String))
    (metadata : List (String × PesCallerCountMetadata)) :
    (cnfMaxSatOrderedCaller cursor rows initial metadata).2.1.1 =
      cnfMaxSatPreparedRun (cnfMaxSatSourceNames primary cursor rows)
        (cnfMaxSatSourcePackets primary cursor rows ready) initial.1 := by
  rw [current_cnf_maxsat_ordered_caller_factored]
  change ((cnfMaxSatFreshAllocated cursor rows).foldl
    (fun state record => pesNamedDictionaryRun state (cnfMaxSatOrderedRecordedEvents record)) initial).1 = _
  rw [current_cnf_maxsat_ordered_recorded_run primary cursor rows ready,
    current_cnf_maxsat_ordered_run_state]

theorem current_cnf_maxsat_ordered_return_metadata (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatSourceNormalize rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    returned.2.2.1 = primary ∧ returned.2.2.2 = cnfMaxSatFreshMetadata cursor labeled ∧
      ((returned.2.2.2).map Prod.fst).Nodup := by
  dsimp only
  simp only [cnfMaxSatOrderedReturn,current_cnf_maxsat_ordered_caller_factored,List.nil_append]
  exact ⟨True.intro,True.intro,current_cnf_maxsat_fresh_metadata_distinct _ _⟩

theorem current_cnf_maxsat_ordered_return_valid (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String) :
    pesNamedDictionaryValid (cnfMaxSatOrderedReturn primary rows reserved).1.1
      (cnfMaxSatOrderedReturn primary rows reserved).1.2 := by
  unfold cnfMaxSatOrderedReturn
  apply current_cnf_maxsat_ordered_caller_valid
  simp [pesNamedDictionaryValid,cnfMaxSatEmptyStore]

theorem current_cnf_maxsat_ordered_return_store (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let inputs := current_cnf_maxsat_labeled_inputs primary _
      (fun row member => (current_cnf_maxsat_primary_normalized_ready primary rows ready row member).2)
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String) =
      cnfMaxSatSourceStore (primary.map Prod.snd) cursor labeled inputs := by
  dsimp only
  unfold cnfMaxSatOrderedReturn
  rw [current_cnf_maxsat_source_normalize]
  exact current_cnf_maxsat_ordered_caller_store (primary.map Prod.snd) _ _ _ _ []

theorem current_cnf_maxsat_ordered_return_attains (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
      (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String)
      (cnfMaxSatFreshWitness cursor labeled assignment) =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  dsimp only
  rw [current_cnf_maxsat_ordered_return_store primary rows reserved ready]
  exact current_cnf_maxsat_raw_source_attains primary rows reserved 0 ready assignment

theorem current_cnf_maxsat_ordered_return_lower_bound (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
        (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String) assignment := by
  dsimp only
  rw [current_cnf_maxsat_ordered_return_store primary rows reserved ready]
  exact current_cnf_maxsat_raw_source_lower_bound primary rows _ ready assignment

end CryptoQUBO
