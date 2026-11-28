module
public import CryptoQUBO.CurrentCnfPreludeCoveredSound
public import CryptoQUBO.CurrentPesLiteralAllocationHistoryBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_reference_identity (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (original : String → Bool)
    (h : ∀ key∈keys,∀ value,metadata key=some value → pesTaggedValue value original=some (original key)) :
    pesTaggedReferenceRun metadata keys (fun name => some (original name))=(fun name => some (original name)) := by
  induction keys with
  | nil => rfl
  | cons key rest ih =>
    have hs : pesTaggedReferenceStep metadata (fun name => some (original name)) key=
        (fun name => some (original name)) := by
      cases he : metadata key with
      | none => simp [pesTaggedReferenceStep,he]
      | some value =>
        have hv := h key (List.mem_cons_self) value he
        simpa only [pesTaggedReferenceStep,he,Option.getD_some,hv] using
          (Function.update_eq_self key (fun name => some (original name)))
    change pesTaggedReferenceRun metadata rest (pesTaggedReferenceStep metadata (fun name => some (original name)) key)=_
    rw [hs]
    exact ih (fun name hn => h name (List.mem_cons_of_mem _ hn))

theorem current_cnf_prelude_step_keys (state : PesTaggedCallerState) (seeds : List String)
    (op : PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used) :
    (pesLiteralCallerStep state op).dictionary.keys=state.dictionary.keys++pesLiteralStepAllocatedNames state op := by
  cases op with
  | equality C limit candidate =>
    apply current_pes_tagged_insert_fresh_keys
    intro hn
    exact current_pes_fresh_unused state.used candidate (h.keysReserved _ hn)
  | nf call =>
    exact current_pes_tagged_allocated_insert_keys _ _ state.used call.candidates state.dictionary h.keysReserved

theorem current_cnf_prelude_run_keys (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    (pesLiteralCallerRun state operations).dictionary.keys=state.dictionary.keys++pesLiteralAllocatedNames state operations := by
  induction operations generalizing state with
  | nil => simp [pesLiteralCallerRun,pesLiteralAllocatedNames]
  | cons op rest ih =>
    change (pesLiteralCallerRun (pesLiteralCallerStep state op) rest).dictionary.keys=_
    rw [ih _ (current_pes_literal_step_ready state seeds op h ha.1) ha.2,
      current_cnf_prelude_step_keys state seeds op h]
    simp only [pesLiteralAllocatedNames,List.append_assoc]

theorem current_cnf_prelude_reference_old_used (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent state.dictionary.values original) :
    ∀ name∈state.used,pesTaggedReferenceRun (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys (fun name => some (original name)) name=some (original name) := by
  let final := pesLiteralCallerRun state operations
  have hold : ∀ key∈state.dictionary.keys,∀ value,final.dictionary.values key=some value →
      pesTaggedValue value original=some (original key) := by
    intro key hk value hv
    have he := current_pes_literal_run_old_lookup state seeds operations h ha key (h.keysReserved key hk)
    exact hc key value (he ▸ hv)
  intro name hn
  rw [current_cnf_prelude_run_keys state seeds operations h ha]
  change ((state.dictionary.keys++pesLiteralAllocatedNames state operations).foldl
    (pesTaggedReferenceStep final.dictionary.values) (fun name => some (original name))) name=_
  rw [List.foldl_append]
  change pesTaggedReferenceRun final.dictionary.values (pesLiteralAllocatedNames state operations)
    (pesTaggedReferenceRun final.dictionary.values state.dictionary.keys (fun name => some (original name))) name=_
  rw [current_cnf_prelude_reference_identity final.dictionary.values state.dictionary.keys original hold]
  apply current_pes_tagged_reference_run_frame
  intro hm
  exact current_pes_literal_allocations_unused state operations name hm hn

end CryptoQUBO
