module
public import CryptoQUBO.CurrentCnfFormmapGroupReturn
public import CryptoQUBO.CurrentIlpPackedPairPositions
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfFormmapVectorEncoding (_group : List (List Int)) : Type :=
  Σ m : Nat,(Fin m → Nat) × List Int

def cnfFormmapVectorAsEncoding (group : List (List Int))
    (v : CnfFormmapVectorEncoding group) : CnfFormmapGroupEncoding group :=
  ⟨v.1,v.2.1,ilpPackedExtract (cnfFormmapGroupOrder group).length v.1 v.2.2⟩

theorem current_cnf_formmap_vector_cache_provider (group : List (List Int))
    (v : CnfFormmapVectorEncoding group)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hr : IlpPackedVectorRows v.2.2 v.2.1 cached) :
    IlpFunctionProvider (cnfFormmapVectorAsEncoding group v).2.2 v.2.1
      (fun u => cnfFormmapSortedFunction group u=true) := by
  exact current_cnf_formmap_cache_provider _ _ cached _ hk
    (current_ilp_packed_vector_provider v.2.2 v.2.1 cached hr)

theorem current_cnf_formmap_vector_group_providers (groups : List (List (List Int)))
    (vm : Nat → Option String)
    (vectors : (group : List (List Int)) → CnfFormmapVectorEncoding group)
    (cached : (group : List (List Int)) → Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : ∀ group∈groups,
      (cnfNaryTruthMask _ (cached group),(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hr : ∀ group∈groups,IlpPackedVectorRows (vectors group).2.2 (vectors group).2.1 (cached group)) :
    ∀ map∈groups.map (cnfFormmapEncodedMap vm
      (fun group => cnfFormmapVectorAsEncoding group (vectors group))),MixedSourceProvider map := by
  apply current_cnf_formmap_encoded_providers
  intro group hg
  exact current_cnf_formmap_vector_cache_provider group (vectors group) (cached group)
    (hk group hg) (hr group hg)

theorem current_cnf_formmap_group_input_names (group : List (List Int))
    (vm : Nat → Option String) (used : List String)
    (hi : ∀ row∈group,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used)
    (e : CnfFormmapGroupEncoding group) :
    ∀ name∈mixedSourceWires (cnfFormmapGroupMap group vm e.1 e.2.1 e.2.2),name∈used := by
  intro name hm
  change name∈List.ofFn (cnfFormmapGroupInputs group vm) at hm
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hm
  have hv : (cnfFormmapGroupOrder group).get i∈cnfFormmapGroupVars group := by
    apply (Finset.mem_sort (α:=Nat) (· ≤ ·)).mp
    exact List.get_mem _ _
  obtain ⟨row,hr,lit,hl,he⟩ := (current_cnf_formmap_group_vars group _).mp hv
  obtain ⟨name,hn,hu⟩ := hi row hr lit hl
  change (vm ((cnfFormmapGroupOrder group).get i)).getD ""∈used
  rw [←he,hn]
  simpa using hu

end CryptoQUBO
