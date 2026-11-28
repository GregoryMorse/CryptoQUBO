module
public import CryptoQUBO.CurrentCnfCheckedCacheState
public import CryptoQUBO.CurrentCnfFormmapRawEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCheckedCacheResultMap (vm : Nat → Option String)
    (result : CnfCheckedCacheGroupResult) : MixedSourceMap :=
  cnfFormmapGroupMap result.1 vm result.2.1 result.2.2.1
    (ilpPackedExtract (cnfFormmapGroupOrder result.1).length result.2.1
      (ilpPackedOffsetNormalize (cnfFormmapGroupOrder result.1).length result.2.1
        result.2.2.2.1))

theorem current_cnf_checked_result_maps_truth (vm : Nat → Option String)
    (results : List CnfCheckedCacheGroupResult) (groups : List (List (List Int)))
    (he : results.map Sigma.fst=groups) (preMaps : List MixedSourceMap)
    (x : String → Bool) :
    (∀ map∈preMaps++results.map (cnfCheckedCacheResultMap vm),MixedSourceSatisfied x map) ↔
      (∀ map∈preMaps,MixedSourceSatisfied x map) ∧
      (∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true) := by
  subst groups
  simp only [List.forall_mem_append,List.forall_mem_map]
  apply and_congr_right
  intro _
  constructor
  · intro h group hg
    obtain ⟨result,hm,rfl⟩ := List.mem_map.mp hg
    exact (current_cnf_formmap_group_map_satisfied result.1 vm _ _ _ x).mp (h result hm)
  · intro h result hm
    exact (current_cnf_formmap_group_map_satisfied result.1 vm _ _ _ x).mpr
      (h result.1 (List.mem_map.mpr ⟨result,hm,rfl⟩))

theorem current_cnf_checked_group_run_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hvKeys : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (preMaps : List MixedSourceMap)
    (hpreInputs : ∀ map∈preMaps,∀ name∈mixedSourceWires map,name∈used)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hs : ∀ rs,(sortRows rs).Perm rs)
    (formmaps : List (Finset Nat)) (rows : List (List Int))
    (hd : rows.Nodup) (hr : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows order sortRows formmaps rows).1=some (results,last)) :
    let groups := (cnfFormmapFindRows order sortRows formmaps rows).1
    let maps := preMaps++results.map (cnfCheckedCacheResultMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm preMaps rows
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro groups maps residual base longRows shortRows
  obtain ⟨hgroups,hproviders⟩ := current_cnf_checked_cache_run_providers offer groups results last hcache vm
  have ha := current_cnf_formmap_finder_accounting order ho sortRows hs formmaps rows hd
  have hsub : residual.Sublist rows := ha.2.1
  have hg : ∀ result∈results,∀ row∈result.1,row∈rows := by
    have hp := (current_cnf_formmap_initial_buckets rows hd).1.symm.trans
      (current_cnf_formmap_bucket_find_perm order ho sortRows hs formmaps (cnfFormmapBucketBuild rows []))
    intro result hm row hrow
    have hgroup : result.1∈groups := hgroups ▸ List.mem_map.mpr ⟨result,hm,rfl⟩
    exact hp.mem_iff.mpr (List.mem_append_left _ (List.mem_flatten.mpr ⟨result.1,hgroup,hrow⟩))
  have hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used := by
    intro map hm
    rcases List.mem_append.mp hm with hm | hm
    · exact hpreInputs map hm
    · obtain ⟨result,hresult,rfl⟩ := List.mem_map.mp hm
      exact current_cnf_formmap_group_input_names result.1 vm used
        (fun row hrow => hi row (hg result hresult row hrow))
        ⟨result.2.1,result.2.2.1,_⟩
  have hprov : ∀ map∈maps,MixedSourceProvider map := by
    intro map hm
    rcases List.mem_append.mp hm with hm | hm
    · exact hpreProviders map hm
    · obtain ⟨result,hresult,rfl⟩ := List.mem_map.mp hm
      exact hproviders result hresult
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  obtain ⟨variableKeys,hkeys,hexact,_,_,hcorrect⟩ :=
    current_cnf_source_residual_return_complete_correct limit hl used vm oldKeys hvKeys hv maps
      operations he hinputs hprov residual (hsub.nodup hd)
      (fun row hm => hr row (hsub.subset hm))
      (fun row hm => hn row (hsub.subset hm))
      (fun row hm => hi row (hsub.subset hm))
  let finalUsed := mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys
  let names := cnfCommonTraceNames finalUsed 0 0
  have hc : ∀ name∈finalUsed,∃ i,names i=name := by
    intro name hm
    apply current_cnf_common_trace_inventory_covers finalUsed 0 0 name
    simp [cnfCommonTraceInventory,hm]
  refine ⟨operations,he,variableKeys,hkeys,hexact,_,names,hc,?_⟩
  apply current_cnf_formmap_extraction_return_correct names order ho sortRows hs formmaps rows hd
    used vm preMaps maps _ _ (hcorrect _ names hc)
  intro original
  exact current_cnf_checked_result_maps_truth vm results groups hgroups preMaps original

theorem current_cnf_checked_group_raw_binding_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hs : ∀ rs,(sortRows rs).Perm rs)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (keys : List (Finset Int)) (hkeys : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int)
    (herepr : ∀ key∈keys,(enumerate key).toFinset=key)
    (henodup : ∀ key∈keys,(enumerate key).Nodup)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows order sortRows formmaps (cnfNormalizeWithKeys keys enumerate)).1=
        some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := cnfNormalizeWithKeys keys enumerate
    let groups := (cnfFormmapFindRows order sortRows formmaps rows).1
    let maps := preMaps++results.map (cnfCheckedCacheResultMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm preMaps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro used vm oldKeys rows groups maps residual base longRows shortRows
  have hg := current_cnf_source_binding_guards incoming bindings preMaps
  have hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used := by
    intro row hr lit ht
    have hd := (hg.1 lit.natAbs).mpr (hbound row hr lit ht)
    cases he : vm lit.natAbs with
    | none => exact False.elim (hd he)
    | some name => exact ⟨name,rfl,hg.2.1 _ _ he⟩
  have hnrm := current_cnf_normalized_residual_input_guards used vm raw keys hkeys enumerate
    herepr henodup hn hi
  obtain ⟨operations,he,variableKeys,hnd,hd,N,names,hcover,hcorrect⟩ :=
    current_cnf_checked_group_run_return_total limit hl used vm oldKeys
      (fun key h => (hg.1 key).mp h) hg.2.1 preMaps hg.2.2 hpreProviders
      order ho sortRows hs formmaps rows hnrm.1 hnrm.2.1 hnrm.2.2.1 hnrm.2.2.2
      offer results last hcache
  refine ⟨operations,he,variableKeys,hnd,hd,N,names,hcover,?_⟩
  intro original
  have h := hcorrect original
  simpa only [rows,current_cnf_normalize_with_keys_truth raw keys hkeys enumerate herepr] using h


end CryptoQUBO
