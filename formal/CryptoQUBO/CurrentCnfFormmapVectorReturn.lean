module
public import CryptoQUBO.CurrentCnfFormmapVectorCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_formmap_vector_return_total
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
    (vectors : (group : List (List Int)) → CnfFormmapVectorEncoding group)
    (cached : (group : List (List Int)) → Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : ∀ group∈(cnfFormmapFindRows order sortRows formmaps rows).1,
      (cnfNaryTruthMask _ (cached group),(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hcert : ∀ group∈(cnfFormmapFindRows order sortRows formmaps rows).1,
      let n := (cnfFormmapGroupOrder group).length
      let m := (vectors group).1
      (vectors group).2.2.length=(n+m)*(n+m+1)/2+1 ∧
      IlpPackedVectorRows (vectors group).2.2 (vectors group).2.1 (cached group)) :
    let groups := (cnfFormmapFindRows order sortRows formmaps rows).1
    let encoding := fun group => cnfFormmapVectorAsEncoding group (vectors group)
    let maps := preMaps++groups.map (cnfFormmapEncodedMap vm encoding)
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
  intro groups encoding maps residual base longRows shortRows
  have ha := current_cnf_formmap_finder_accounting order ho sortRows hs formmaps rows hd
  have hsub : residual.Sublist rows := ha.2.1
  have hg : ∀ group∈groups,∀ row∈group,row∈rows := by
    have hp := (current_cnf_formmap_initial_buckets rows hd).1.symm.trans
      (current_cnf_formmap_bucket_find_perm order ho sortRows hs formmaps (cnfFormmapBucketBuild rows []))
    intro group hgroup row hrow
    exact hp.mem_iff.mpr (List.mem_append_left _ (List.mem_flatten.mpr ⟨group,hgroup,hrow⟩))
  have hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used := by
    intro map hm
    rcases List.mem_append.mp hm with hm | hm
    · exact hpreInputs map hm
    · obtain ⟨group,hgroup,rfl⟩ := List.mem_map.mp hm
      exact current_cnf_formmap_group_input_names group vm used
        (fun row hrow => hi row (hg group hgroup row hrow)) (encoding group)
  have hproviders : ∀ map∈maps,MixedSourceProvider map := by
    intro map hm
    rcases List.mem_append.mp hm with hm | hm
    · exact hpreProviders map hm
    · exact current_cnf_formmap_vector_group_providers groups vm vectors cached hk
        (fun group hgroup => (hcert group hgroup).2) map hm
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  obtain ⟨variableKeys,hkeys,hexact,_,_,hcorrect⟩ :=
    current_cnf_source_residual_return_complete_correct limit hl used vm oldKeys hvKeys hv maps
      operations he hinputs hproviders residual (hsub.nodup hd)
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
  exact current_cnf_formmap_group_return_correct names order ho sortRows hs formmaps rows hd
    used vm preMaps encoding _ (hcorrect _ names hc)

end CryptoQUBO
