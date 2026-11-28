module
public import CryptoQUBO.CurrentCnfPreludeEmissionSupport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeIncomingState (base : Nat) (state : PesTaggedCallerState) (vm : Nat → Option String)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) : CnfNussleinLongState :=
  ((pesLiteralCallerRun state operations).counter.toNat,(pesLiteralCallerRun state operations).used,
    cnfPreludeNumericMapRun base state vm operations,fun _ => none,pesLiteralNamedSparseRun state operations initial)

theorem current_cnf_prelude_run_counter_nonnegative (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (hc : 0≤state.counter) :
    0≤(pesLiteralCallerRun state operations).counter := by
  induction operations generalizing state with
  | nil => exact hc
  | cons op rest ih => exact ih _ (le_trans hc (current_cnf_prelude_counter_mono state op))

theorem current_cnf_prelude_incoming_well_formed (base : Nat) (state : PesTaggedCallerState)
    (seeds : List String) (vm : Nat → Option String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat)
    (hv : ∀ key name,vm key=some name → name∈state.used) (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    cnfNussleinLongWellFormed base (cnfPreludeIncomingState base state vm operations initial) := by
  refine ⟨current_cnf_prelude_map_run_bound base state vm operations hc hb,
    current_cnf_prelude_map_run_reserved base state vm operations hv,?_,
    current_cnf_prelude_run_sparse_support state seeds operations h ha initial hs⟩
  intro name value he
  cases he

theorem current_cnf_prelude_incoming_rows_valid (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String)
    (rows : List (List (Bool × Nat)))
    (hr : ∀ row∈rows,∀ lit∈row,lit.2≤base ∧ ∃ name,vm lit.2=some name ∧ name∈state.used) :
    cnfNussleinLongRowsValid base (cnfPreludeIncomingState base state vm operations initial) rows := by
  intro row hrow lit hlit
  obtain ⟨hb,name,hm,hn⟩ := hr row hrow lit hlit
  refine ⟨by dsimp [cnfPreludeIncomingState];omega,name,?_,current_pes_literal_run_used_mono state operations name hn⟩
  exact (current_cnf_prelude_map_run_below base state vm operations lit.2 hb).trans hm

theorem current_cnf_prelude_incoming_exact_map_domain (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String)
    (hc : 0≤state.counter) (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∃ keys : List Nat,keys.Nodup ∧ ∀ key,
      (cnfPreludeIncomingState base state vm operations initial).2.2.1 key≠none ↔ key∈keys := by
  let keys := (List.range (base+(pesLiteralCallerRun state operations).counter.toNat+1)).filter
    (fun key => decide (cnfPreludeNumericMapRun base state vm operations key≠none))
  refine ⟨keys,List.nodup_range.filter _,?_⟩
  intro key
  change cnfPreludeNumericMapRun base state vm operations key≠none ↔ _
  simp only [keys,List.mem_filter,List.mem_range,decide_eq_true_eq]
  constructor
  · intro hn
    cases he : cnfPreludeNumericMapRun base state vm operations key with
    | none => exact False.elim (hn he)
    | some name =>
      have hh := current_cnf_prelude_map_run_bound base state vm operations hc hb key name he
      exact ⟨by omega,by simp⟩
  · exact fun h => h.2

theorem current_cnf_prelude_incoming_tagged_reserved (base : Nat) (state : PesTaggedCallerState)
    (seeds : List String) (vm : Nat → Option String) (operations : List PesLiteralCallerOperation)
    (initial : PesNamedSparseState String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hv : cnfPreludeDictionaryValid state.dictionary) (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    cnfPreludeTaggedReserved (cnfPreludeIncomingState base state vm operations initial).2.1
      (pesLiteralCallerRun state operations).dictionary.values :=
  current_cnf_prelude_run_reserved state seeds operations h hv ha

theorem current_cnf_prelude_incoming_function_delta (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    cnfOnlyFunctionMetadata (cnfPreludeIncomingState base state vm operations initial).2.2.2.1 ∧
    (∀ x,cnfNussleinLongMetadataConsistent (cnfPreludeIncomingState base state vm operations initial).2.2.2.1 x) ∧
    (∀ name value,(pesLiteralCallerRun state operations).dictionary.values name=some value →
      (cnfPreludeIncomingState base state vm operations initial).2.2.2.1 name=none) := by
  refine ⟨current_cnf_only_function_empty,?_,fun _ _ _ => rfl⟩
  intro x name value he
  cases he

end CryptoQUBO
