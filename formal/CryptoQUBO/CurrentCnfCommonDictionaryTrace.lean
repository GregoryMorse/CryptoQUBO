module
public import CryptoQUBO.CurrentCnfCommonTraceFoldBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

noncomputable def cnfCommonInventoryVarMap (used : List String) (start count : Nat)
    (vm : Nat → Option String) : Nat → Fin (cnfCommonTraceInventory used start count).card :=
  fun v => cnfCommonTraceIndex used start count ((vm v).getD "")

noncomputable def cnfCommonInventoryAux (used : List String) (start count : Nat) :
    Fin count → Fin (cnfCommonTraceInventory used start count).card :=
  fun j => cnfCommonTraceIndex used start count
    (pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j)

def cnfCommonDictionaryEvent (vm : Nat → Option String)
    (groups : List ((Nat × Nat) × List (List Int))) (j : Fin groups.length) : CnfCommonCoupledEvent :=
  ((((vm (groups.get j).1.1).getD "",(vm (groups.get j).1.2).getD ""),
    (cnfCommonIndexedCodes groups j).map (fun code => (code.1,(vm code.2).getD ""))),
    cnfCommonIndexedColumn groups j)

def cnfCommonDictionaryRun (base start : Nat) (used : List String) (vm : Nat → Option String)
    (metadata : String → Option ((String × String) × Nat)) (store : PesNamedSparseState String)
    (groups : List ((Nat × Nat) × List (List Int))) : CnfCommonCoupledState :=
  cnfCommonCoupledRun base (start,used,vm,metadata,store) (List.ofFn (cnfCommonDictionaryEvent vm groups))

theorem current_cnf_common_dictionary_event_physical (used : List String) (start : Nat)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (groups : List ((Nat × Nat) × List (List Int))) :
    cnfCommonPhysicalEvent (cnfCommonTraceNames used start groups.length)
      (cnfCommonIndexedPhysicalRows groups (cnfCommonInventoryVarMap used start groups.length vm))
      (cnfCommonIndexedColumn groups)
      (fun j => cnfCommonInventoryVarMap used start groups.length vm (groups.get j).1.1)
      (fun j => cnfCommonInventoryVarMap used start groups.length vm (groups.get j).1.2)=
      cnfCommonDictionaryEvent vm groups := by
  funext j
  simp only [cnfCommonPhysicalEvent,cnfCommonIndexedPhysicalRows,cnfCommonPhysicalRows,
    cnfCommonInventoryVarMap,List.map_map,Function.comp_def,
    current_cnf_common_trace_index_varmap used start groups.length vm hv,cnfCommonDictionaryEvent] <;> rfl

theorem current_cnf_common_dictionary_store_physical (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat)) (store : PesNamedSparseState String)
    (groups : List ((Nat × Nat) × List (List Int))) :
    (cnfCommonDictionaryRun base start used vm metadata store groups).2.2.2.2=
      cnfCommonFinderFamilyRun (cnfCommonTraceNames used start groups.length)
        (cnfCommonInventoryVarMap used start groups.length vm) groups
        (cnfCommonInventoryAux used start groups.length) store := by
  unfold cnfCommonDictionaryRun
  rw [←current_cnf_common_dictionary_event_physical used start vm hv groups]
  apply current_cnf_common_coupled_physical_store
  intro j
  exact current_cnf_common_trace_index_aux used start groups.length j

theorem current_cnf_common_dictionary_metadata_physical (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat)) (store : PesNamedSparseState String)
    (groups : List ((Nat × Nat) × List (List Int))) :
    (cnfCommonDictionaryRun base start used vm metadata store groups).2.2.2.1=
      cnfCommonMetadataFamily
        (pesFreshAuxLabels used (fun j : Fin groups.length => "s" ++ toString (start+j.val)))
        (fun j => (vm (groups.get j).1.1).getD "")
        (fun j => (vm (groups.get j).1.2).getD "") (cnfCommonIndexedColumn groups)
        (List.finRange groups.length) metadata := by
  unfold cnfCommonDictionaryRun
  rw [←current_cnf_common_dictionary_event_physical used start vm hv groups]
  have h := current_cnf_common_coupled_physical_metadata (cnfCommonTraceNames used start groups.length)
    (cnfCommonIndexedPhysicalRows groups (cnfCommonInventoryVarMap used start groups.length vm))
    (cnfCommonIndexedColumn groups)
    (fun j => cnfCommonInventoryVarMap used start groups.length vm (groups.get j).1.1)
    (fun j => cnfCommonInventoryVarMap used start groups.length vm (groups.get j).1.2)
    (cnfCommonInventoryAux used start groups.length) base (start,used,vm,metadata,store)
    (current_cnf_common_trace_index_aux used start groups.length)
  simpa only [cnfCommonInventoryAux,cnfCommonInventoryVarMap,
    current_cnf_common_trace_index_aux,current_cnf_common_trace_index_varmap used start groups.length vm hv] using h

theorem current_cnf_common_dictionary_finder_zero_set (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat)) (store : PesNamedSparseState String)
    (hs : cnfCommonStoreReserved used store) (originalRows : List (List Int))
    (priorGroups : List (List (List Int))) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    let names := cnfCommonTraceNames used start groups.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfCommonDictionaryRun base start used vm metadata store groups).2.2.2.2 x=
        pesNamedFiniteEnergy names store original) ↔
      ∀ row∈originalRows,row.length=3 → cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro groups names
  rw [current_cnf_common_dictionary_store_physical base start used vm hv metadata store groups]
  have hr : ∀ row∈originalRows,∀ lit∈row,
      names (cnfCommonInventoryVarMap used start groups.length vm lit.natAbs)∈used := by
    intro row hm lit hmem
    rw [cnfCommonInventoryVarMap,current_cnf_common_trace_index_varmap used start groups.length vm hv]
    obtain ⟨name,he⟩ := hinputs row hm lit hmem
    simpa only [he,Option.getD_some] using hv lit.natAbs name he
  have hsupport : ∀ u v,(store.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
    intro u v h
    cases he : store.entries (u,v) with
    | none => simp [he] at h
    | some value => exact hs u v value he
  have h := current_cnf_common_finder_family_zero_set names
    (cnfCommonInventoryVarMap used start groups.length vm) originalRows priorGroups hd hl hn
    store used hr hsupport original (cnfCommonInventoryAux used start groups.length)
    (fun j : Fin groups.length => "s" ++ toString (start+j.val))
    (current_cnf_common_trace_index_aux used start groups.length)
  simpa only [names,cnfCommonInventoryVarMap,
    current_cnf_common_trace_index_varmap used start groups.length vm hv] using h

theorem current_cnf_common_dictionary_finder_reserved (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (hm : ∀ name value,metadata name=some value → name∈used ∧ value.1.1∈used ∧ value.1.2∈used)
    (store : PesNamedSparseState String) (hs : cnfCommonStoreReserved used store)
    (originalRows : List (List Int)) (priorGroups : List (List (List Int)))
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfCommonCoupledReserved (cnfCommonDictionaryRun base start used vm metadata store
      (cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups))) := by
  let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
  let names := cnfCommonTraceNames used start groups.length
  have hr : ∀ row∈originalRows,∀ lit∈row,
      names (cnfCommonInventoryVarMap used start groups.length vm lit.natAbs)∈used := by
    intro row hrow lit hmem
    rw [cnfCommonInventoryVarMap,current_cnf_common_trace_index_varmap used start groups.length vm hv]
    obtain ⟨name,he⟩ := hinputs row hrow lit hmem
    simpa only [he,Option.getD_some] using hv lit.natAbs name he
  obtain ⟨ha,hb,hrows⟩ := current_cnf_common_indexed_reservations names
    (cnfCommonInventoryVarMap used start groups.length vm) originalRows
    (cnfCommonTaggedExcluded priorGroups) hd hl hn used hr
  apply current_cnf_common_coupled_run_reserved base (start,used,vm,metadata,store) _ ⟨hv,hm,hs⟩
  intro event he
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp he
  rw [←congrFun (current_cnf_common_dictionary_event_physical used start vm hv groups) j]
  refine ⟨ha j,hb j,?_⟩
  intro row hrow
  obtain ⟨physical,hphysical,rfl⟩ := List.mem_map.mp hrow
  exact hrows j physical hphysical

end CryptoQUBO
