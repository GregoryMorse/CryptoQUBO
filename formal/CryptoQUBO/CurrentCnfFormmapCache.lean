module
public import CryptoQUBO.CurrentCnfFormmapFunction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nary_truth_mask_injective (n : Nat)
    (f g : Assignment n → Bool) (h : cnfNaryTruthMask n f=cnfNaryTruthMask n g) : f=g := by
  funext u
  have he := congrArg (fun mask => Nat.testBit mask (cnfNaryTruthIndex n u)) h
  simpa only [current_cnf_nary_truth_mask_bit] using he

theorem current_cnf_nary_truth_mask_eq_iff (n : Nat) (f g : Assignment n → Bool) :
    cnfNaryTruthMask n f=cnfNaryTruthMask n g ↔ f=g := by
  exact ⟨current_cnf_nary_truth_mask_injective n f g,fun h => congrArg _ h⟩

theorem current_cnf_formmap_cache_provider {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f g : Assignment n → Bool)
    (hkey : (cnfNaryTruthMask n f,n)=(cnfNaryTruthMask n g,n))
    (hp : IlpFunctionProvider q codes (fun u => f u=true)) :
    IlpFunctionProvider q codes (fun u => g u=true) := by
  have he := current_cnf_nary_truth_mask_injective n f g (congrArg Prod.fst hkey)
  simpa only [he] using hp

def cnfFormmapGroupMap (group : List (List Int)) (vm : Nat → Option String)
    (m : Nat) (codes : Fin m → Nat)
    (q : Quadratic ((cnfFormmapGroupOrder group).length+m)) : MixedSourceMap :=
  .inr ⟨_,m,cnfFormmapGroupInputs group vm,codes,q,
    fun u => cnfFormmapSortedFunction group u=true⟩

theorem current_cnf_formmap_group_map_satisfied (group : List (List Int))
    (vm : Nat → Option String) (m : Nat) (codes : Fin m → Nat)
    (q : Quadratic ((cnfFormmapGroupOrder group).length+m)) (x : String → Bool) :
    MixedSourceSatisfied x (cnfFormmapGroupMap group vm m codes q) ↔
      ∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true := by
  exact current_cnf_formmap_sorted_function group vm x

theorem current_cnf_formmap_group_map_provider (group : List (List Int))
    (vm : Nat → Option String) (m : Nat) (codes : Fin m → Nat)
    (q : Quadratic ((cnfFormmapGroupOrder group).length+m))
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hp : IlpFunctionProvider q codes (fun u => cached u=true)) :
    MixedSourceProvider (cnfFormmapGroupMap group vm m codes q) := by
  exact current_cnf_formmap_cache_provider q codes cached _ hk hp

theorem current_cnf_formmap_maps_satisfied (groups : List (List (List Int)))
    (vm : Nat → Option String) (make : List (List Int) → MixedSourceMap)
    (hm : ∀ group∈groups,∀ x : String → Bool,
      MixedSourceSatisfied x (make group) ↔
        ∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true)
    (preMaps : List MixedSourceMap) (x : String → Bool) :
    (∀ map∈preMaps++groups.map make,MixedSourceSatisfied x map) ↔
      (∀ map∈preMaps,MixedSourceSatisfied x map) ∧
      (∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true) := by
  simp only [List.forall_mem_append,List.forall_mem_map]
  exact and_congr_right (fun _ => forall_congr' (fun group =>
    forall_congr' (fun hg => hm group hg x)))

end CryptoQUBO
