module
public import CryptoQUBO.CurrentCnfFormmapFixedReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Ordered finite dictionary snapshot: duplicate keys retain their last value.
def cnfSourceBindingMap (bindings : List (Nat × String)) : Nat → Option String :=
  cnfNumericEntriesRun (fun _ => none) bindings

-- A covering reservation list; names may repeat or alias across distinct keys.
def cnfSourceBindingUsed (incoming : List String) (bindings : List (Nat × String))
    (maps : List MixedSourceMap) : List String :=
  incoming++bindings.map Prod.snd++maps.flatMap mixedSourceWires

theorem current_cnf_source_binding_guards (incoming : List String)
    (bindings : List (Nat × String)) (maps : List MixedSourceMap) :
    (∀ key,cnfSourceBindingMap bindings key≠none ↔ key∈bindings.map Prod.fst) ∧
    (∀ key name,cnfSourceBindingMap bindings key=some name →
      name∈cnfSourceBindingUsed incoming bindings maps) ∧
    (∀ map∈maps,∀ name∈mixedSourceWires map,
      name∈cnfSourceBindingUsed incoming bindings maps) := by
  refine ⟨?_,?_,?_⟩
  · intro key
    simpa only [cnfSourceBindingMap,ne_eq,not_true_eq_false,false_or] using
      current_cnf_numeric_entries_run_domain (fun _ => none) bindings key
  · apply current_cnf_numeric_entries_run_reserved (fun _ => none) bindings
    · intro key name h
      cases h
    · intro entry hm
      simp only [cnfSourceBindingUsed,List.mem_append]
      exact Or.inl (Or.inr (List.mem_map.mpr ⟨entry,hm,rfl⟩))
  · intro map hm name hn
    simp only [cnfSourceBindingUsed,List.mem_append]
    exact Or.inr (List.mem_flatMap.mpr ⟨map,hm,hn⟩)

theorem current_cnf_formmap_raw_binding_return_total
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
    (vectors : (group : List (List Int)) → CnfFormmapVectorEncoding group)
    (cached : (group : List (List Int)) → Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : ∀ group∈(cnfFormmapFindRows order sortRows formmaps (cnfNormalizeWithKeys keys enumerate)).1,
      (cnfNaryTruthMask _ (cached group),(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hcert : ∀ group∈(cnfFormmapFindRows order sortRows formmaps (cnfNormalizeWithKeys keys enumerate)).1,
      ilpFixedReturnCheck (vectors group).2.2 (vectors group).2.1 (cached group)=true) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := cnfNormalizeWithKeys keys enumerate
    let groups := (cnfFormmapFindRows order sortRows formmaps rows).1
    let encoding := fun group => cnfFormmapVectorAsEncoding group (cnfFormmapNormalizedVector group (vectors group))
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
          CnfSourceResidualReturnCorrect names used vm preMaps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro used vm oldKeys rows groups encoding maps residual base longRows shortRows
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
    current_cnf_formmap_fixed_checked_return_total limit hl used vm oldKeys
      (fun key h => (hg.1 key).mp h) hg.2.1 preMaps hg.2.2 hpreProviders
      order ho sortRows hs formmaps rows hnrm.1 hnrm.2.1 hnrm.2.2.1 hnrm.2.2.2
      vectors cached hk hcert
  refine ⟨operations,he,variableKeys,hnd,hd,N,names,hcover,?_⟩
  intro original
  have h := hcorrect original
  simpa only [rows,current_cnf_normalize_with_keys_truth raw keys hkeys enumerate herepr] using h

end CryptoQUBO
