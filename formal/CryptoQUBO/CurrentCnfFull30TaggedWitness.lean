module
public import CryptoQUBO.CurrentCnfCommonTaggedWitness
public import CryptoQUBO.CurrentCnfWholeFull30Caller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_tagged_ready_of_inputs (base : Nat) (state : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent)
    (hi : ∀ event∈events,cnfCommonCoupledInputs state.2.1 event) : CnfCommonTaggedReady base state events := by
  induction events generalizing state with
  | nil => trivial
  | cons event rest ih =>
    refine ⟨hi event List.mem_cons_self,ih _ ?_⟩
    intro next hn
    exact current_cnf_common_coupled_inputs_mono _ _ next
      (current_cnf_common_coupled_step_used_mono base state event) (hi next (List.mem_cons_of_mem _ hn))

theorem current_cnf_common_run_binary_reserved (base : Nat) (state : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hi : CnfCommonTaggedReady base state events) :
    cnfShortBinaryReserved (cnfCommonCoupledRun base state events).2.1
      (cnfCommonCoupledRun base state events).2.2.2.1 := by
  induction events generalizing state with
  | nil => exact hb
  | cons event rest ih => exact ih _ (current_cnf_common_step_binary_reserved base state event hb hi.1) hi.2

theorem current_cnf_common_run_binary_old_frame (base : Nat) (state : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) (name : String) (hn : name∈state.2.1) :
    (cnfCommonCoupledRun base state events).2.2.2.1 name=state.2.2.2.1 name := by
  induction events generalizing state with
  | nil => rfl
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base state event) rest).2.2.2.1 name=_
    rw [ih _ (current_cnf_common_coupled_step_used_mono base state event name hn)]
    exact current_cnf_common_submap_frame _ _ _ _ _ _
      (by intro he;exact current_pes_fresh_unused state.2.1 ("s" ++ toString state.1) (he ▸ hn))

theorem current_cnf_full30_tagged_witness (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved initial.2.1 old)
    (hb : cnfShortBinaryReserved initial.2.1 initial.2.2.2.1)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hi : ∀ j∈order,cnfCommonCoupledInputs initial.2.1 (cnfCommonDictionaryEvent initial.2.2.1 groups j))
    (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old initial.2.2.2.1) original) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonFull30DynamicRun base groups order initial).2.2.2.1) x := by
  rw [current_cnf_common_full30_dynamic_run,
    current_cnf_common_dynamic_run_snapshot base groups order initial initial.2.2.1 (fun _ _ => rfl) hkeys]
  apply current_cnf_common_run_tagged_witness base initial _ old ho hb
  · apply current_cnf_common_tagged_ready_of_inputs
    intro event he
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp he
    exact hi j hj
  · exact hc

theorem current_cnf_full30_binary_old_frame (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (name : String) (hn : name∈initial.2.1) :
    (cnfCommonFull30DynamicRun base groups order initial).2.2.2.1 name=initial.2.2.2.1 name := by
  rw [current_cnf_common_full30_dynamic_run,
    current_cnf_common_dynamic_run_snapshot base groups order initial initial.2.2.1 (fun _ _ => rfl) hkeys]
  exact current_cnf_common_run_binary_old_frame base initial _ name hn

theorem current_cnf_whole_full30_tagged_witness {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (firstOrder : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (ho : cnfPreludeTaggedReserved used old)
    (hkeys : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hi : ∀ j : Fin groups.length,cnfCommonCoupledInputs used (cnfCommonDictionaryEvent vm groups j))
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent old original) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfWholeFull30Run base start used vm (fun _ => none) ids coeff firstOrder groups rows excluded initial).2.2.2.1) x := by
  exact current_cnf_full30_tagged_witness base groups (List.finRange groups.length)
    (start,used,vm,(fun _ => none),cnfFirstDictionaryRun vm ids coeff firstOrder initial) old ho
    (by intro name value he;cases he) (fun j _ => hkeys j) (fun j _ => hi j) original hc

theorem current_cnf_whole_full30_tagged_old_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (firstOrder : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (hkeys : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (name : String) (hn : name∈used) :
    cnfShortTaggedMetadata old
      (cnfWholeFull30Run base start used vm (fun _ => none) ids coeff firstOrder groups rows excluded initial).2.2.2.1 name=old name := by
  have hf := current_cnf_full30_binary_old_frame base groups (List.finRange groups.length)
    (start,used,vm,(fun _ => none),cnfFirstDictionaryRun vm ids coeff firstOrder initial)
    (fun j _ => hkeys j) name hn
  change (cnfCommonFull30DynamicRun base groups (List.finRange groups.length)
    (start,used,vm,(fun _ => none),cnfFirstDictionaryRun vm ids coeff firstOrder initial)).2.2.2.1 name=none at hf
  change cnfShortTaggedMetadata old
    (cnfCommonFull30DynamicRun base groups (List.finRange groups.length)
      (start,used,vm,(fun _ => none),cnfFirstDictionaryRun vm ids coeff firstOrder initial)).2.2.2.1 name=old name
  simp [cnfShortTaggedMetadata,hf]

end CryptoQUBO
