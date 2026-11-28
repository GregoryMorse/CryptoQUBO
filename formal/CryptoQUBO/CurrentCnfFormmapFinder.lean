module
public import CryptoQUBO.CurrentCnfFormmapSelection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_formmap_insert_keys (row : List Int) (buckets : List CnfFormmapBucket) :
    (cnfFormmapBucketInsert row buckets).map Prod.fst=
      if cnfFormmapClauseKey row∈buckets.map Prod.fst then buckets.map Prod.fst
      else buckets.map Prod.fst++[cnfFormmapClauseKey row] := by
  induction buckets with
  | nil => simp [cnfFormmapBucketInsert]
  | cons b bs ih =>
    by_cases he : b.1=cnfFormmapClauseKey row
    · simp [cnfFormmapBucketInsert,he]
    · by_cases hm : cnfFormmapClauseKey row∈bs.map Prod.fst
      · simp [cnfFormmapBucketInsert,he,ih,hm,Ne.symm he]
      · simp [cnfFormmapBucketInsert,he,ih,hm,Ne.symm he]

theorem current_cnf_formmap_insert_keys_nodup (row : List Int) (buckets : List CnfFormmapBucket)
    (hd : (buckets.map Prod.fst).Nodup) :
    ((cnfFormmapBucketInsert row buckets).map Prod.fst).Nodup := by
  rw [current_cnf_formmap_insert_keys]
  split_ifs with hm
  · exact hd
  · apply List.nodup_append.mpr
    refine ⟨hd,by simp,?_⟩
    intro a ha b hb
    have he : b=cnfFormmapClauseKey row := List.mem_singleton.mp hb
    subst b
    intro he
    exact hm (he ▸ ha)

theorem current_cnf_formmap_build_keys_nodup (rows : List (List Int)) (buckets : List CnfFormmapBucket)
    (hd : (buckets.map Prod.fst).Nodup) :
    ((cnfFormmapBucketBuild rows buckets).map Prod.fst).Nodup := by
  induction rows generalizing buckets with
  | nil => exact hd
  | cons row rest ih => exact ih _ (current_cnf_formmap_insert_keys_nodup row buckets hd)

theorem current_cnf_formmap_source_base (rows : List (List Int)) (oldKeys : List Nat)
    (vm : Nat → Option String) (hk : ∀ key,vm key≠none → key∈oldKeys)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfCallerSourceBase rows oldKeys=cnfShortMaximum oldKeys := by
  apply max_eq_right
  apply (current_cnf_short_maximum_bound _ _).mpr
  intro key hm
  obtain ⟨row,hr,hm⟩ := List.mem_flatMap.mp hm
  obtain ⟨lit,ht,rfl⟩ := List.mem_map.mp hm
  obtain ⟨name,he⟩ := hi row hr lit ht
  exact current_cnf_short_maximum_member oldKeys lit.natAbs (hk lit.natAbs (by rw [he];exact Option.some_ne_none name))

theorem current_cnf_formmap_removal_base_frame (rows group : List (List Int)) (oldKeys : List Nat)
    (vm : Nat → Option String) (hk : ∀ key,vm key≠none → key∈oldKeys)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfCallerSourceBase (cnfFormmapRemoveGroup rows group) oldKeys=cnfCallerSourceBase rows oldKeys := by
  rw [current_cnf_formmap_source_base rows oldKeys vm hk hi]
  exact current_cnf_formmap_source_base _ oldKeys vm hk
    (fun row hm => hi row ((current_cnf_formmap_remove_sublist rows group).subset hm))

def cnfFormmapFindRows (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (sortRows : List (List Int) → List (List Int)) (formmaps : List (Finset Nat)) (rows : List (List Int)) :=
  cnfFormmapBucketFind order sortRows formmaps (cnfFormmapBucketBuild rows [])

theorem current_cnf_formmap_finder_accounting
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmaps : List (Finset Nat)) (rows : List (List Int)) (hd : rows.Nodup) :
    let found := cnfFormmapFindRows order sortRows formmaps rows
    let residual := cnfFormmapRemoveGroup rows found.1.flatten
    CnfFormmapRemovalValid rows found.1.flatten ∧ residual.Sublist rows ∧
      residual.Perm (cnfFormmapBucketRows found.2) ∧
      ∀ x : Nat → Bool,(∀ row∈rows,cnfSignedTruth row x=true) ↔
        (∀ group∈found.1,∀ row∈group,cnfSignedTruth row x=true) ∧
        (∀ row∈residual,cnfSignedTruth row x=true) := by
  intro found residual
  have hi := (current_cnf_formmap_initial_buckets rows hd).1
  have hf := current_cnf_formmap_bucket_find_perm order ho sortRows hr formmaps (cnfFormmapBucketBuild rows [])
  have hp : rows.Perm (found.1.flatten++cnfFormmapBucketRows found.2) := hi.symm.trans hf
  have hn := List.nodup_append.mp (hp.nodup_iff.mp hd)
  have hv := current_cnf_formmap_removal_valid rows found.1.flatten hd hn.1
    (fun row hm => hp.mem_iff.mpr (List.mem_append_left _ hm))
  have he := (current_cnf_formmap_remove_perm rows found.1.flatten hv).symm.trans hp
  refine ⟨hv,current_cnf_formmap_remove_sublist rows found.1.flatten,(List.perm_append_left_iff _).mp he,?_⟩
  intro x
  have ht := current_cnf_formmap_remove_truth rows found.1.flatten hv x
  constructor
  · intro h
    have hh := ht.mp h
    exact ⟨fun group hg row hm => hh.1 row (List.mem_flatten.mpr ⟨group,hg,hm⟩),hh.2⟩
  · rintro ⟨hg,hr⟩
    apply ht.mpr
    refine ⟨?_,hr⟩
    intro row hm
    obtain ⟨group,hg',hm⟩ := List.mem_flatten.mp hm
    exact hg group hg' row hm

theorem current_cnf_formmap_finder_empty
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (sortRows : List (List Int) → List (List Int)) (rows : List (List Int)) :
    (cnfFormmapFindRows order sortRows [] rows).1=[] ∧
      cnfFormmapRemoveGroup rows (cnfFormmapFindRows order sortRows [] rows).1.flatten=rows := ⟨rfl,rfl⟩

theorem current_cnf_formmap_extraction_return_correct {N : Nat} (names : Fin N ↪o String)
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmaps : List (Finset Nat)) (rows : List (List Int)) (hd : rows.Nodup)
    (used : List String) (vm : Nat → Option String) (preMaps allMaps : List MixedSourceMap)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (hm : ∀ original : String → Bool,
      (∀ map∈allMaps,MixedSourceSatisfied original map) ↔
        (∀ map∈preMaps,MixedSourceSatisfied original map) ∧
        (∀ group∈(cnfFormmapFindRows order sortRows formmaps rows).1,∀ row∈group,
          cnfSignedTruth row (fun key => original ((vm key).getD ""))=true))
    (hc : CnfSourceResidualReturnCorrect names used vm allMaps
      (cnfFormmapRemoveGroup rows (cnfFormmapFindRows order sortRows formmaps rows).1.flatten) result) :
    CnfSourceResidualReturnCorrect names used vm preMaps rows result := by
  have haccount := (current_cnf_formmap_finder_accounting order ho sortRows hr formmaps rows hd).2.2.2
  intro original
  have he : ((∀ map∈allMaps,MixedSourceSatisfied original map) ∧
      (∀ row∈cnfFormmapRemoveGroup rows (cnfFormmapFindRows order sortRows formmaps rows).1.flatten,
        cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ↔
      (∀ map∈preMaps,MixedSourceSatisfied original map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true) := by
    rw [hm original]
    constructor
    · rintro ⟨⟨hp,hg⟩,hr⟩
      exact ⟨hp,(haccount _).mpr ⟨hg,hr⟩⟩
    · rintro ⟨hp,hrows⟩
      obtain ⟨hg,hr⟩ := (haccount _).mp hrows
      exact ⟨⟨hp,hg⟩,hr⟩
  have h := hc original
  exact ⟨h.1.trans he,h.2.1,fun ht => h.2.2 (he.mpr ht)⟩

end CryptoQUBO
