module
public import CryptoQUBO.CurrentCnfPythonMutableSetTraversal
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Finite SetTrieMap API state. Keys and stored immutable clause objects are
-- retained; the library's internal data structure/host implementation is a
-- separate refinement obligation. The caller takes a snapshot before removal.
def currentCnfPythonTrieDelete (key : Finset Nat)
    (state : List (Finset Nat × List CnfPythonFrozenClause)) :=
  state.filter (fun bucket => decide (bucket.1 ≠ key))

def currentCnfPythonTrieSelected (formmap : Finset Nat) (state : List CnfPythonFrozenBucket) :=
  (state.filter (fun bucket => decide (bucket.1 ⊆ formmap))).mergeSort (fun a b =>
    ((compare a.1.card b.1.card).then (compare (a.1.sort (· ≤ ·)) (b.1.sort (· ≤ ·)))).isLE)

-- For each selected (k,val), remove k first, then append sorted(val). Values
-- come from the original iterator snapshot, exactly as in the source loop.
def currentCnfPythonTrieDrain : List (Finset Nat × List CnfPythonFrozenClause) →
    List (Finset Nat × List CnfPythonFrozenClause) → List CnfPythonFrozenClause →
      List CnfPythonFrozenClause × List (Finset Nat × List CnfPythonFrozenClause)
  | [], state, group => (group,state)
  | bucket :: rest, state, group =>
      currentCnfPythonTrieDrain rest (currentCnfPythonTrieDelete bucket.1 state)
        (group ++ cnfPythonFrozenSourceSort bucket.2)

theorem current_cnf_python_trie_drain (selected state : List CnfPythonFrozenBucket)
    (group : List CnfPythonFrozenClause) :
    currentCnfPythonTrieDrain selected state group =
      (group ++ selected.flatMap (fun bucket => cnfPythonFrozenSourceSort bucket.2),
       state.filter (fun bucket => decide (bucket.1 ∉ selected.map Prod.fst))) := by
  unfold CnfPythonFrozenBucket at *
  induction selected generalizing state group with
  | nil =>
      simp [currentCnfPythonTrieDrain]
  | cons bucket rest ih =>
      rcases bucket with ⟨key,clauses⟩
      rw [currentCnfPythonTrieDrain,ih]
      simp only [List.flatMap_cons,List.append_assoc]
      congr 1
      simp only [currentCnfPythonTrieDelete,List.filter_filter]
      apply List.filter_congr
      intro item _
      rcases item with ⟨other,objects⟩
      change (decide (other ∉ rest.map Prod.fst) && decide (other ≠ key)) =
        decide (other ∉ key :: rest.map Prod.fst)
      simp only [List.mem_cons,not_or,Bool.decide_and,ne_eq,eq_comm,Bool.and_comm]

theorem current_cnf_python_trie_selected_decode (formmap : Finset Nat)
    (state : List CnfPythonFrozenBucket) :
    cnfPythonFrozenBucketDecode (currentCnfPythonTrieSelected formmap state) =
      cnfSourceBucketOrder true formmap
        ((cnfPythonFrozenBucketDecode state).filter (cnfFormmapBucketSelected formmap)) := by
  simp only [cnfPythonFrozenBucketDecode,currentCnfPythonTrieSelected,
    cnfSourceBucketOrder,ite_true,List.filter_map,
    cnfFormmapBucketSelected,Function.comp_def]
  exact List.map_mergeSort (fun _ _ _ _ => rfl)

theorem current_cnf_python_trie_selected_remaining (formmap : Finset Nat)
    (state : List CnfPythonFrozenBucket) :
    state.filter (fun bucket => decide
      (bucket.1 ∉ (currentCnfPythonTrieSelected formmap state).map Prod.fst)) =
      state.filter (fun bucket => !decide (bucket.1 ⊆ formmap)) := by
  apply List.filter_congr
  intro bucket member
  have same : bucket.1 ∈ (currentCnfPythonTrieSelected formmap state).map Prod.fst ↔
      bucket.1 ⊆ formmap := by
    constructor
    · intro found
      obtain ⟨other,hm,key⟩ := List.mem_map.mp found
      have chosen := List.mem_filter.mp
        ((List.mergeSort_perm _ _).mem_iff.mp hm)
      exact key ▸ of_decide_eq_true chosen.2
    · intro subset
      apply List.mem_map.mpr
      refine ⟨bucket,?_,rfl⟩
      exact (List.mergeSort_perm _ _).mem_iff.mpr (List.mem_filter.mpr ⟨member,by simpa⟩)
  simp only [decide_not,same]

def currentCnfPythonTrieFind : List (Finset Nat) → List CnfPythonFrozenBucket →
    List (List CnfPythonFrozenClause) × List CnfPythonFrozenBucket
  | [], state => ([],state)
  | formmap :: rest, state =>
      let drained := currentCnfPythonTrieDrain (currentCnfPythonTrieSelected formmap state) state []
      let later := currentCnfPythonTrieFind rest drained.2
      (drained.1 :: later.1,later.2)

theorem current_cnf_python_trie_find_decode (formmaps : List (Finset Nat))
    (state : List CnfPythonFrozenBucket) :
    let found := currentCnfPythonTrieFind formmaps state
    (found.1.map (List.map CnfPythonFrozenClause.iteration),cnfPythonFrozenBucketDecode found.2) =
      cnfFormmapBucketFind (cnfSourceBucketOrder true) cnfSourceClauseSort formmaps
        (cnfPythonFrozenBucketDecode state) := by
  induction formmaps generalizing state with
  | nil => rfl
  | cons formmap rest ih =>
      simp only [currentCnfPythonTrieFind,current_cnf_python_trie_drain,List.nil_append,
        current_cnf_python_trie_selected_remaining,List.map_cons]
      have later := ih (state.filter (fun bucket => !decide (bucket.1 ⊆ formmap)))
      have first := congrArg Prod.fst later
      have last := congrArg Prod.snd later
      dsimp only at first last
      have selected := current_cnf_python_trie_selected_decode formmap state
      have kept : cnfPythonFrozenBucketDecode
          (state.filter (fun bucket => !decide (bucket.1 ⊆ formmap))) =
          (cnfPythonFrozenBucketDecode state).filter
            (fun bucket => !cnfFormmapBucketSelected formmap bucket) := by
        simp only [cnfPythonFrozenBucketDecode,List.filter_map,
          cnfFormmapBucketSelected,Function.comp_def]
      simp only [cnfFormmapBucketFind]
      rw [←kept,←first,←last]
      congr 2
      rw [List.map_flatMap]
      have result := congrArg
        (fun buckets => buckets.flatMap (fun bucket => cnfSourceClauseSort bucket.2)) selected
      simpa only [cnfPythonFrozenBucketDecode,List.flatMap_map,
        current_cnf_python_frozen_source_sort_decode] using result

end CryptoQUBO
