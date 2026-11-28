module
public import CryptoQUBO.CurrentIlpFixedReturnCheck
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFormmapNormalizedVector (group : List (List Int))
    (v : CnfFormmapVectorEncoding group) : CnfFormmapVectorEncoding group :=
  ⟨v.1,v.2.1,ilpPackedOffsetNormalize (cnfFormmapGroupOrder group).length v.1 v.2.2⟩

theorem current_cnf_formmap_fixed_checked_return_total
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
      ilpFixedReturnCheck (vectors group).2.2 (vectors group).2.1 (cached group)=true) :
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
          CnfSourceResidualReturnCorrect names used vm preMaps rows
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  exact current_cnf_formmap_vector_return_total limit hl used vm oldKeys hvKeys hv preMaps
    hpreInputs hpreProviders order ho sortRows hs formmaps rows hd hr hn hi
    (fun group => cnfFormmapNormalizedVector group (vectors group)) cached hk
    (fun group hg => current_ilp_postprocess_certificate _ _ _ _ _
      ((current_ilp_fixed_return_check_exact _ _ _).mp (hcert group hg)))

end CryptoQUBO
