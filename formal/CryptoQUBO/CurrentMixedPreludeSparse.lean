module
public import CryptoQUBO.CurrentMixedPreludeMap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def mixedPreludeSparseRun : PesTaggedCallerState → List MixedPreludeOperation →
    PesNamedSparseState String → PesNamedSparseState String
  | _,[],initial => initial
  | state,op::rest,initial => mixedPreludeSparseRun (mixedPreludeCallerStep state op) rest
      (mixedPreludeSparseStep state initial op)

def mixedPreludeIncomingState (base : Nat) (state : PesTaggedCallerState) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String) : CnfNussleinLongState :=
  ((mixedPreludeCallerRun state operations).counter.toNat,(mixedPreludeCallerRun state operations).used,
    mixedPreludeNumericMapRun base state vm operations,fun _ => none,mixedPreludeSparseRun state operations initial)

theorem current_mixed_prelude_step_canonical (state : PesTaggedCallerState)
    (op : MixedPreludeOperation) (initial : PesNamedSparseState String)
    (hc : cnfSparseCanonical initial.entries) :
    cnfSparseCanonical (mixedPreludeSparseStep state initial op).entries := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate => exact hc
    | nf call => exact current_cnf_prelude_events_canonical initial hc _
  · exact current_ilp_source_events_canonical q inputs _ initial hc

theorem current_mixed_prelude_run_canonical (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String)
    (hc : cnfSparseCanonical initial.entries) :
    cnfSparseCanonical (mixedPreludeSparseRun state operations initial).entries := by
  induction operations generalizing state initial with
  | nil => exact hc
  | cons op rest ih => exact ih _ _ (current_mixed_prelude_step_canonical state op initial hc)

theorem current_mixed_prelude_step_support (state : PesTaggedCallerState) (seeds : List String)
    (op : MixedPreludeOperation) (initial : PesNamedSparseState String)
    (h : PesTaggedReady state.dictionary seeds state.used) (ha : MixedPreludeAvailable seeds state op)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    ∀ u v,((mixedPreludeSparseStep state initial op).entries (u,v)).getD 0≠0 →
      u∈(mixedPreludeCallerStep state op).used ∧ v∈(mixedPreludeCallerStep state op).used := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate =>
      intro u v hn
      obtain ⟨hu,hv⟩ := hs u v hn
      exact ⟨current_pes_literal_step_used_mono state (.equality C limit candidate) u hu,
        current_pes_literal_step_used_mono state (.equality C limit candidate) v hv⟩
    | nf call => exact current_cnf_prelude_nf_sparse_support state seeds call h ha initial hs
  · apply current_ilp_source_events_support
    · intro i
      exact List.mem_append_left _ (current_ilp_function_inputs_reserved state.dictionary seeds state.used inputs h ha i)
    · intro j
      exact List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
    · intro u v hn
      obtain ⟨hu,hv⟩ := hs u v hn
      exact ⟨List.mem_append_left _ hu,List.mem_append_left _ hv⟩

theorem current_mixed_prelude_run_support (state : PesTaggedCallerState) (seeds : List String)
    (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    ∀ u v,((mixedPreludeSparseRun state operations initial).entries (u,v)).getD 0≠0 →
      u∈(mixedPreludeCallerRun state operations).used ∧ v∈(mixedPreludeCallerRun state operations).used := by
  induction operations generalizing state initial with
  | nil => exact hs
  | cons op rest ih =>
    exact ih _ _ (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2
      (current_mixed_prelude_step_support state seeds op initial h ha.1 hs)

theorem current_mixed_prelude_incoming_well_formed (base : Nat) (state : PesTaggedCallerState)
    (seeds : List String) (vm : Nat → Option String) (operations : List MixedPreludeOperation)
    (initial : PesNamedSparseState String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat)
    (hv : ∀ key name,vm key=some name → name∈state.used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    cnfNussleinLongWellFormed base (mixedPreludeIncomingState base state vm operations initial) := by
  refine ⟨current_mixed_prelude_map_run_bound base state vm operations hc hb,
    current_mixed_prelude_map_run_reserved base state vm operations hv,?_,
    current_mixed_prelude_run_support state seeds operations initial h ha hs⟩
  intro name value he
  cases he

theorem current_mixed_prelude_literal_sparse_run (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    mixedPreludeSparseRun state (operations.map Sum.inl) initial=pesLiteralNamedSparseRun state operations initial := by
  induction operations generalizing state initial with
  | nil => rfl
  | cons op rest ih => cases op <;> exact ih _ _

theorem current_mixed_prelude_literal_incoming (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    mixedPreludeIncomingState base state vm (operations.map Sum.inl) initial=
      cnfPreludeIncomingState base state vm operations initial := by
  simp only [mixedPreludeIncomingState,cnfPreludeIncomingState,current_mixed_prelude_literal_run,
    current_mixed_prelude_literal_map_run,current_mixed_prelude_literal_sparse_run]
  rfl

theorem current_mixed_prelude_incoming_rows_valid (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String)
    (rows : List (List (Bool × Nat)))
    (hr : ∀ row∈rows,∀ lit∈row,lit.2≤base ∧ ∃ name,vm lit.2=some name ∧ name∈state.used) :
    cnfNussleinLongRowsValid base (mixedPreludeIncomingState base state vm operations initial) rows := by
  intro row hrow lit hlit
  obtain ⟨hb,name,hm,hn⟩ := hr row hrow lit hlit
  refine ⟨by dsimp [mixedPreludeIncomingState];omega,name,?_,current_mixed_prelude_run_used_mono state operations name hn⟩
  exact (current_mixed_prelude_map_run_below base state vm operations lit.2 hb).trans hm

theorem current_mixed_prelude_incoming_exact_map_domain (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String)
    (hc : 0≤state.counter) (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∃ keys : List Nat,keys.Nodup ∧ ∀ key,
      (mixedPreludeIncomingState base state vm operations initial).2.2.1 key≠none ↔ key∈keys := by
  let keys := (List.range (base+(mixedPreludeCallerRun state operations).counter.toNat+1)).filter
    (fun key => decide (mixedPreludeNumericMapRun base state vm operations key≠none))
  refine ⟨keys,List.nodup_range.filter _,?_⟩
  intro key
  change mixedPreludeNumericMapRun base state vm operations key≠none ↔ _
  simp only [keys,List.mem_filter,List.mem_range,decide_eq_true_eq]
  constructor
  · intro hn
    cases he : mixedPreludeNumericMapRun base state vm operations key with
    | none => exact False.elim (hn he)
    | some name =>
      have hh := current_mixed_prelude_map_run_bound base state vm operations hc hb key name he
      exact ⟨by omega,by simp⟩
  · exact fun h => h.2

theorem current_mixed_prelude_incoming_tagged_reserved (base : Nat) (state : PesTaggedCallerState)
    (seeds : List String) (vm : Nat → Option String) (operations : List MixedPreludeOperation)
    (initial : PesNamedSparseState String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hv : cnfPreludeDictionaryValid state.dictionary) (ha : MixedPreludeOperationsAvailable seeds state operations) :
    cnfPreludeTaggedReserved (mixedPreludeIncomingState base state vm operations initial).2.1
      (mixedPreludeCallerRun state operations).dictionary.values :=
  current_mixed_prelude_run_reserved state seeds operations h hv ha

theorem current_mixed_prelude_incoming_function_delta (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String) :
    cnfOnlyFunctionMetadata (mixedPreludeIncomingState base state vm operations initial).2.2.2.1 ∧
    (∀ x,cnfNussleinLongMetadataConsistent (mixedPreludeIncomingState base state vm operations initial).2.2.2.1 x) ∧
    (∀ name value,(mixedPreludeCallerRun state operations).dictionary.values name=some value →
      (mixedPreludeIncomingState base state vm operations initial).2.2.2.1 name=none) := by
  refine ⟨current_cnf_only_function_empty,?_,fun _ _ _ => rfl⟩
  intro x name value he
  cases he

end CryptoQUBO
