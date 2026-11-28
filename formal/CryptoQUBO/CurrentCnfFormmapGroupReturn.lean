module
public import CryptoQUBO.CurrentCnfFormmapCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- This packages supplied synthesis output; it asserts no solver success/optimality.
def CnfFormmapGroupEncoding (group : List (List Int)) : Type :=
  Σ m : Nat,(Fin m → Nat) × Quadratic ((cnfFormmapGroupOrder group).length+m)

def cnfFormmapEncodedMap (vm : Nat → Option String)
    (encoding : (group : List (List Int)) → CnfFormmapGroupEncoding group)
    (group : List (List Int)) : MixedSourceMap :=
  cnfFormmapGroupMap group vm (encoding group).1 (encoding group).2.1 (encoding group).2.2

theorem current_cnf_formmap_encoded_maps (groups : List (List (List Int)))
    (vm : Nat → Option String)
    (encoding : (group : List (List Int)) → CnfFormmapGroupEncoding group)
    (preMaps : List MixedSourceMap) (x : String → Bool) :
    (∀ map∈preMaps++groups.map (cnfFormmapEncodedMap vm encoding),MixedSourceSatisfied x map) ↔
      (∀ map∈preMaps,MixedSourceSatisfied x map) ∧
      (∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true) := by
  apply current_cnf_formmap_maps_satisfied
  intro group hg original
  exact current_cnf_formmap_group_map_satisfied group vm _ _ _ original

theorem current_cnf_formmap_encoded_providers (groups : List (List (List Int)))
    (vm : Nat → Option String)
    (encoding : (group : List (List Int)) → CnfFormmapGroupEncoding group)
    (hp : ∀ group∈groups,IlpFunctionProvider (encoding group).2.2 (encoding group).2.1
      (fun u => cnfFormmapSortedFunction group u=true)) :
    ∀ map∈groups.map (cnfFormmapEncodedMap vm encoding),MixedSourceProvider map := by
  intro map hm
  obtain ⟨group,hg,rfl⟩ := List.mem_map.mp hm
  exact hp group hg

theorem current_cnf_formmap_group_return_correct {N : Nat} (names : Fin N ↪o String)
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmaps : List (Finset Nat)) (rows : List (List Int)) (hd : rows.Nodup)
    (used : List String) (vm : Nat → Option String) (preMaps : List MixedSourceMap)
    (encoding : (group : List (List Int)) → CnfFormmapGroupEncoding group)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (hc : CnfSourceResidualReturnCorrect names used vm
      (preMaps++(cnfFormmapFindRows order sortRows formmaps rows).1.map
        (cnfFormmapEncodedMap vm encoding))
      (cnfFormmapRemoveGroup rows (cnfFormmapFindRows order sortRows formmaps rows).1.flatten) result) :
    CnfSourceResidualReturnCorrect names used vm preMaps rows result := by
  apply current_cnf_formmap_extraction_return_correct names order ho sortRows hr formmaps rows hd
    used vm preMaps _ result _ hc
  intro original
  exact current_cnf_formmap_encoded_maps _ vm encoding preMaps original

end CryptoQUBO
