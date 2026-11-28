module
public import CryptoQUBO.CurrentAffineRetainedProjection
public import Mathlib.Data.List.MinMax
public import Mathlib.Data.List.Sigma
public import Mathlib.Data.Finset.Sort
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentAffineSparseIncident (rows : List (Nat × (Finset String × Bool)))
    (name : String) : List (Nat × (Finset String × Bool)) :=
  rows.filter (fun entry => name∈entry.2.1)

def currentAffineSparseMinStep {β : Type} [LinearOrder β]
    (score : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (name : String) (rows : List (Nat × (Finset String × Bool))) :
    List (Nat × (Finset String × Bool)) :=
  match (currentAffineSparseIncident rows name).argmin (score rows name) with
  | none => rows
  | some entry => currentAffineSparseStep name entry.1 entry.2 rows

theorem current_affine_sparse_step_unique (name : String) (key : Nat)
    (pivot : Finset String × Bool) (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) :
    ((currentAffineSparseStep name key pivot rows).map Prod.fst).Nodup := by
  have sub : ((rows.filter (fun entry => entry.1 != key)).map Prod.fst).Sublist
      (rows.map Prod.fst) := (List.filter_sublist).map Prod.fst
  simpa only [currentAffineSparseStep,List.map_map,Function.comp_def] using sub.nodup unique

theorem current_affine_sparse_min_step_unique {β : Type} [LinearOrder β]
    (score : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (name : String) (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) :
    ((currentAffineSparseMinStep score name rows).map Prod.fst).Nodup := by
  unfold currentAffineSparseMinStep
  split
  · exact unique
  · exact current_affine_sparse_step_unique name _ _ rows unique

theorem current_affine_sparse_min_step_trace {β : Type} [LinearOrder β]
    (score : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (name : String) (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) (hidden : List String)
    (after : List (Nat × (Finset String × Bool)))
    (tail : CurrentAffineSparseTrace hidden (currentAffineSparseMinStep score name rows) after) :
    CurrentAffineSparseTrace (name::hidden) rows after := by
  unfold currentAffineSparseMinStep at tail
  split at tail
  · rename_i empty
    have hi : currentAffineSparseIncident rows name=[] := List.argmin_eq_none.mp empty
    apply CurrentAffineSparseTrace.absent name hidden rows after _ tail
    intro entry he hn
    have hm : entry∈currentAffineSparseIncident rows name := List.mem_filter.mpr ⟨he,by simpa using hn⟩
    rw [hi] at hm
    simp at hm
  · rename_i entry chosen
    have hm := List.argmin_mem chosen
    have both := List.mem_filter.mp hm
    exact CurrentAffineSparseTrace.pivot name hidden rows after entry.1 entry.2 unique
      both.1 (by simpa using both.2) tail

/-- The actual finite remaining-set loop; scores may depend on the complete current dictionary. -/
def currentAffineSparseRun {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (remaining : Finset String) (rows : List (Nat × (Finset String × Bool))) :
    List String × List (Nat × (Finset String × Bool)) :=
  match _chosen : (remaining.sort (· ≤ ·)).argmin (variableScore rows) with
  | none => ([],rows)
  | some name =>
    let tail := currentAffineSparseRun variableScore pivotScore (remaining.erase name)
      (currentAffineSparseMinStep pivotScore name rows)
    (name::tail.1,tail.2)
termination_by remaining.card
decreasing_by
  exact Finset.card_erase_lt_of_mem ((Finset.mem_sort (· ≤ ·)).mp (List.argmin_mem _chosen))

theorem current_affine_sparse_run_complete {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (remaining : Finset String) (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) :
    let result := currentAffineSparseRun variableScore pivotScore remaining rows
    result.1.Nodup ∧ result.1.toFinset=remaining ∧ (result.2.map Prod.fst).Nodup ∧
      CurrentAffineSparseTrace result.1 rows result.2 := by
  revert rows
  refine Finset.strongInductionOn remaining ?_
  intro remaining ih rows unique
  cases picked : (remaining.sort (· ≤ ·)).argmin (variableScore rows) with
  | none =>
    have empty : remaining=∅ := by
        have ht := congrArg List.toFinset (List.argmin_eq_none.mp picked)
        simpa using ht
    rw [currentAffineSparseRun,picked]
    exact ⟨by simp,by simp [empty],unique,CurrentAffineSparseTrace.done rows⟩
  | some name =>
    have hn : name∈remaining := (Finset.mem_sort (· ≤ ·)).mp (List.argmin_mem picked)
    have tail := ih (remaining.erase name) (Finset.erase_ssubset hn)
      (currentAffineSparseMinStep pivotScore name rows)
      (current_affine_sparse_min_step_unique pivotScore name rows unique)
    dsimp only at tail
    obtain ⟨nodup,selected,uniqueAfter,trace⟩ := tail
    rw [currentAffineSparseRun,picked]
    dsimp only
    refine ⟨List.nodup_cons.mpr ⟨?_,nodup⟩,?_,uniqueAfter,?_⟩
    · intro hm
      have hs := List.mem_toFinset.mpr hm
      rw [selected] at hs
      exact (Finset.mem_erase.mp hs).1 rfl
    · rw [List.toFinset_cons,selected,Finset.insert_erase hn]
    · exact current_affine_sparse_min_step_trace pivotScore name rows unique _ _ trace

def currentAffineSparseInit (rows : List (Finset String × Bool)) :
    List (Nat × (Finset String × Bool)) := rows.zipIdx.map (fun entry => (entry.2,entry.1))

theorem current_affine_sparse_init_unique (rows : List (Finset String × Bool)) :
    ((currentAffineSparseInit rows).map Prod.fst).Nodup := by
  simpa only [currentAffineSparseInit,List.map_map,Function.comp_def] using List.nodup_zipIdx_map_snd rows

theorem current_affine_sparse_init_rows (rows : List (Finset String × Bool)) :
    (currentAffineSparseInit rows).map Prod.snd=rows := by
  simp [currentAffineSparseInit,List.map_map,Function.comp_def]

theorem current_affine_sparse_scheduler_retained {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (value : String → Bool) :
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineSystemTruth (currentAffineCleanup (result.2.map Prod.snd) []) value) ↔
    ∃ original,(∀ name,name∉hidden → original name=value name) ∧
      (∀ name,name∈protectedNames → original name=value name) ∧
      currentAffineRetainedTruth relations original ∧ currentAffineSystemTruth before original := by
  dsimp only
  let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
  let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
  have proof := current_affine_sparse_run_complete variableScore pivotScore hidden.toFinset
    (currentAffineSparseInit before) (current_affine_sparse_init_unique before)
  have selected : ∀ name,name∈result.1 ↔ name∈hidden := by
    intro name
    rw [←List.mem_toFinset,proof.2.1,List.mem_toFinset]
  have complete := current_affine_sparse_retained_complete groups referenced protectedNames relations
    result.1 selected (currentAffineSparseInit before) result.2 proof.2.2.2 value
  rw [current_affine_sparse_init_rows] at complete
  simpa only [selected] using complete


/-- Source incidence ignores empty dictionary buckets; membership is exact. -/
def currentAffineSparseIndex (rows : List (Nat × (Finset String × Bool)))
    (name : String) : Finset Nat :=
  ((currentAffineSparseIncident rows name).map Prod.fst).toFinset

def currentAffineSparseDelete (key : Nat) (rows : List (Nat × (Finset String × Bool))) :
    List (Nat × (Finset String × Bool)) := rows.filter (fun entry => entry.1≠key)

def currentAffineSparseWrite (key : Nat) (replacement : Finset String × Bool)
    (rows : List (Nat × (Finset String × Bool))) : List (Nat × (Finset String × Bool)) :=
  rows.map (fun entry => if entry.1=key then (key,replacement) else entry)

def currentAffineIndexDrop (index : String → Finset Nat) (key : Nat)
    (support : Finset String) (name : String) : Finset Nat :=
  if name∈support then (index name).erase key else index name

def currentAffineIndexPatch (index : String → Finset Nat) (key : Nat)
    (oldSupport newSupport : Finset String) (name : String) : Finset Nat :=
  let removed := currentAffineIndexDrop index key oldSupport name
  if name∈newSupport then insert key removed else removed

theorem current_affine_sparse_index_member (rows : List (Nat × (Finset String × Bool)))
    (name : String) (key : Nat) : key∈currentAffineSparseIndex rows name ↔
    ∃ entry∈rows,entry.1=key ∧ name∈entry.2.1 := by
  simp only [currentAffineSparseIndex,currentAffineSparseIncident,List.mem_toFinset,
    List.mem_map,List.mem_filter,decide_eq_true_eq]
  aesop

theorem current_affine_sparse_index_fixed_key (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) (key : Nat) (old : Finset String × Bool)
    (member : (key,old)∈rows) (name : String) :
    key∈currentAffineSparseIndex rows name ↔ name∈old.1 := by
  rw [current_affine_sparse_index_member]
  constructor
  · rintro ⟨entry,he,hkey,hn⟩
    have eq : entry=(key,old) := List.inj_on_of_nodup_map unique he member hkey
    simpa only [eq] using hn
  · intro hn
    exact ⟨(key,old),member,rfl,hn⟩

theorem current_affine_sparse_delete_index (rows : List (Nat × (Finset String × Bool)))
    (key : Nat) (name : String) :
    currentAffineSparseIndex (currentAffineSparseDelete key rows) name=
      (currentAffineSparseIndex rows name).erase key := by
  ext query
  simp only [current_affine_sparse_index_member,currentAffineSparseDelete,List.mem_filter,
    decide_eq_true_eq,Finset.mem_erase]
  aesop

theorem current_affine_sparse_drop_invariant (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) (key : Nat) (old : Finset String × Bool)
    (member : (key,old)∈rows) :
    currentAffineIndexDrop (currentAffineSparseIndex rows) key old.1=
      currentAffineSparseIndex (currentAffineSparseDelete key rows) := by
  funext name
  rw [current_affine_sparse_delete_index]
  by_cases hn : name∈old.1
  · simp only [currentAffineIndexDrop,hn,ite_true]
  · have absent : key∉currentAffineSparseIndex rows name := by
      intro h
      exact hn ((current_affine_sparse_index_fixed_key rows unique key old member name).mp h)
    simp only [currentAffineIndexDrop,hn,ite_false,Finset.erase_eq_of_notMem absent]

theorem current_affine_sparse_write_index (rows : List (Nat × (Finset String × Bool)))
    (key : Nat) (old replacement : Finset String × Bool) (member : (key,old)∈rows)
    (name : String) (query : Nat) :
    query∈currentAffineSparseIndex (currentAffineSparseWrite key replacement rows) name ↔
      if query=key then name∈replacement.1 else query∈currentAffineSparseIndex rows name := by
  rw [current_affine_sparse_index_member]
  by_cases hq : query=key
  · subst query
    simp only [ite_true]
    constructor
    · rintro ⟨entry,he,hkey,hn⟩
      obtain ⟨prior,hp,rfl⟩ := List.mem_map.mp he
      by_cases hk : prior.1=key
      · simpa only [hk,ite_true] using hn
      · simp only [hk,ite_false] at hkey
    · intro hn
      refine ⟨(key,replacement),?_,rfl,hn⟩
      exact List.mem_map.mpr ⟨(key,old),member,by simp⟩
  · simp only [hq,ite_false]
    constructor
    · rintro ⟨entry,he,hkey,hn⟩
      obtain ⟨prior,hp,rfl⟩ := List.mem_map.mp he
      by_cases hk : prior.1=key
      · simp only [hk,ite_true] at hkey
        exact (hq hkey.symm).elim
      · simp only [hk,ite_false] at hkey hn
        exact (current_affine_sparse_index_member rows name query).mpr ⟨prior,hp,hkey,hn⟩
    · intro h
      obtain ⟨entry,he,hkey,hn⟩ := (current_affine_sparse_index_member rows name query).mp h
      have hk : entry.1≠key := by simpa only [hkey] using hq
      refine ⟨entry,?_,hkey,hn⟩
      exact List.mem_map.mpr ⟨entry,he,by simp only [hk,ite_false]⟩

theorem current_affine_sparse_patch_invariant (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) (key : Nat) (old replacement : Finset String × Bool)
    (member : (key,old)∈rows) :
    currentAffineIndexPatch (currentAffineSparseIndex rows) key old.1 replacement.1=
      currentAffineSparseIndex (currentAffineSparseWrite key replacement rows) := by
  funext name
  ext query
  rw [current_affine_sparse_write_index rows key old replacement member name query]
  by_cases hq : query=key
  · subst query
    simp only [ite_true]
    by_cases hn : name∈replacement.1
    · simp [currentAffineIndexPatch,hn]
    · have fixed := current_affine_sparse_index_fixed_key rows unique key old member name
      by_cases ho : name∈old.1
      · simp [currentAffineIndexPatch,currentAffineIndexDrop,hn,ho]
      · have absent : key∉currentAffineSparseIndex rows name := fun h => ho (fixed.mp h)
        simp [currentAffineIndexPatch,currentAffineIndexDrop,hn,ho,absent]
  · by_cases hn : name∈replacement.1 <;> by_cases ho : name∈old.1 <;>
      simp [currentAffineIndexPatch,currentAffineIndexDrop,hn,ho,hq]

end CryptoQUBO
