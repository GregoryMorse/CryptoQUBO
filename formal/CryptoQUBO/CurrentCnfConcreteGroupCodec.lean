module
public import CryptoQUBO.CurrentCnfCheckedGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSourceClauseLessEq (a b : Finset Int) : Bool :=
  ((compare a.card b.card).then (compare (a.sort (· ≤ ·)) (b.sort (· ≤ ·)))).isLE

def cnfSourceNormalizationKeys (raw : List (List Int)) : List (Finset Int) :=
  (cnfNormalizationKeys raw).mergeSort cnfSourceClauseLessEq

def cnfSourceLiteralEnumeration (orders : Finset Int → LinearOrder Int)
    (key : Finset Int) : List Int :=
  let _ : LinearOrder Int := orders key
  key.sort (· ≤ ·)

def cnfSourceClauseSort (rows : List (List Int)) : List (List Int) :=
  rows.mergeSort (fun a b => cnfSourceClauseLessEq a.toFinset b.toFinset)

def cnfSourceBucketOrder (trie : Bool) (_formmap : Finset Nat)
    (buckets : List CnfFormmapBucket) : List CnfFormmapBucket :=
  if trie then buckets.mergeSort (fun a b =>
    ((compare a.1.card b.1.card).then (compare (a.1.sort (· ≤ ·)) (b.1.sort (· ≤ ·)))).isLE)
  else buckets

theorem current_cnf_source_normalization_keys (raw : List (List Int)) :
    (cnfSourceNormalizationKeys raw).Perm (cnfNormalizationKeys raw) := by
  exact List.mergeSort_perm _ _

theorem current_cnf_source_literal_enumeration
    (orders : Finset Int → LinearOrder Int) (key : Finset Int) :
    (cnfSourceLiteralEnumeration orders key).toFinset=key ∧
      (cnfSourceLiteralEnumeration orders key).Nodup := by
  let _ : LinearOrder Int := orders key
  unfold cnfSourceLiteralEnumeration
  exact ⟨Finset.sort_toFinset _ _,Finset.sort_nodup _ _⟩

theorem current_cnf_source_clause_sort (rows : List (List Int)) :
    (cnfSourceClauseSort rows).Perm rows := by
  exact List.mergeSort_perm _ _

theorem current_cnf_source_bucket_order (trie : Bool) (formmap : Finset Nat)
    (buckets : List CnfFormmapBucket) :
    (cnfSourceBucketOrder trie formmap buckets).Perm buckets := by
  cases trie
  · exact List.Perm.refl _
  · exact List.mergeSort_perm _ _

theorem current_cnf_concrete_group_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (trie : Bool) (orders : Finset Int → LinearOrder Int)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps (cnfNormalizeWithKeys (cnfSourceNormalizationKeys raw) (cnfSourceLiteralEnumeration orders))).1=
        some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := cnfNormalizeWithKeys (cnfSourceNormalizationKeys raw) (cnfSourceLiteralEnumeration orders)
    let groups := (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps rows).1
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
  exact current_cnf_checked_group_raw_binding_return_total limit hl incoming bindings preMaps
    hpreProviders (cnfSourceBucketOrder trie) (current_cnf_source_bucket_order trie)
    cnfSourceClauseSort current_cnf_source_clause_sort formmaps raw hn hbound
    (cnfSourceNormalizationKeys raw) (current_cnf_source_normalization_keys raw)
    (cnfSourceLiteralEnumeration orders)
    (fun key _ => (current_cnf_source_literal_enumeration orders key).1)
    (fun key _ => (current_cnf_source_literal_enumeration orders key).2)
    offer results last hcache

end CryptoQUBO
