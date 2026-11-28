module
public import CryptoQUBO.CurrentXorKahnSourceRun
public import Mathlib.Data.List.Nodup
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorIncrementIndices : List Nat → (Nat → Nat) → (Nat → Nat)
  | [],counts => counts
  | node::rest,counts => currentXorIncrementIndices rest
    (fun key => if key=node then counts key+1 else counts key)

theorem current_xor_increment_indices_count (indices : List Nat) (counts : Nat → Nat)
    (key : Nat) : currentXorIncrementIndices indices counts key=counts key+indices.count key := by
  induction indices generalizing counts with
  | nil => simp [currentXorIncrementIndices]
  | cons node rest ih =>
    rw [currentXorIncrementIndices,ih]
    by_cases equal : key=node
    · subst key
      simp [Nat.add_comm,Nat.add_left_comm]
    · simp [equal,Ne.symm equal]

def currentXorSourceRowIncidence (rowVars : Nat → Finset String) (processed : Nat)
    («variable» : String) : List Nat :=
  (List.range processed).filter (fun index => decide («variable»∈rowVars index))

theorem current_xor_source_row_incidence_member (rowVars : Nat → Finset String)
    (processed index : Nat) («variable» : String) :
    index∈currentXorSourceRowIncidence rowVars processed «variable» ↔
      index<processed ∧ «variable»∈rowVars index := by
  simp [currentXorSourceRowIncidence]

theorem current_xor_source_row_incidence_count (rowVars : Nat → Finset String)
    (processed index : Nat) («variable» : String) :
    (currentXorSourceRowIncidence rowVars processed «variable»).count index=
      if index<processed ∧ «variable»∈rowVars index then 1 else 0 := by
  have distinct : (currentXorSourceRowIncidence rowVars processed «variable»).Nodup :=
    List.nodup_range.filter _
  by_cases present : index<processed ∧ «variable»∈rowVars index
  · rw [ite_eq_left present]
    exact List.count_eq_one_of_mem distinct
      ((current_xor_source_row_incidence_member rowVars processed index «variable»).mpr present)
  · rw [ite_eq_right present]
    have notPositive : ¬0<(currentXorSourceRowIncidence rowVars processed «variable»).count index := by
      intro positive
      exact present ((current_xor_source_row_incidence_member rowVars processed index «variable»).mp
        (List.count_pos_iff.mp positive))
    omega

def currentXorSourceIncidenceAppend (incidence : String → List Nat)
    (newVars : Finset String) (index : Nat) («variable» : String) : List Nat :=
  if «variable»∈newVars then incidence «variable»++[index] else incidence «variable»

theorem current_xor_source_incidence_append_step (rowVars : Nat → Finset String)
    (index : Nat) :
    currentXorSourceIncidenceAppend (currentXorSourceRowIncidence rowVars index) (rowVars index) index=
      currentXorSourceRowIncidence rowVars (index+1) := by
  funext «variable»
  by_cases member : «variable»∈rowVars index <;>
    simp [currentXorSourceIncidenceAppend,currentXorSourceRowIncidence,List.range_succ,member]

def currentXorSourceOverlapCounts (incidence : String → List Nat) :
    List String → (Nat → Nat) → (Nat → Nat)
  | [],counts => counts
  | «variable»::rest,counts => currentXorSourceOverlapCounts incidence rest
    (currentXorIncrementIndices (incidence «variable») counts)

theorem current_xor_source_overlap_counts_filter (rowVars : Nat → Finset String)
    (processed : Nat) («variables» : List String) (counts : Nat → Nat) (index : Nat)
    (distinct : «variables».Nodup) :
    currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars processed) «variables» counts index=
      counts index+if index<processed then
        («variables».toFinset.filter (fun «variable» => «variable»∈rowVars index)).card else 0 := by
  induction «variables» generalizing counts with
  | nil => simp [currentXorSourceOverlapCounts]
  | cons «variable» rest ih =>
    obtain ⟨absent,tailDistinct⟩ := List.nodup_cons.mp distinct
    rw [currentXorSourceOverlapCounts,ih _ tailDistinct,current_xor_increment_indices_count,
      current_xor_source_row_incidence_count]
    have filterAbsent : «variable»∉rest.toFinset.filter (fun name => name∈rowVars index) := by
      intro member
      exact absent (List.mem_toFinset.mp (Finset.mem_filter.mp member).1)
    by_cases prior : index<processed
    · by_cases member : «variable»∈rowVars index
      · simp [List.toFinset_cons,Finset.filter_insert,prior,member,filterAbsent]
        omega
      · simp [List.toFinset_cons,Finset.filter_insert,prior,member]
    · simp [prior]

/-- Every complete distinct source set iteration gives the exact overlap count. -/
theorem current_xor_source_overlap_counts_complete (rowVars : Nat → Finset String)
    (newIndex oldIndex : Nat) («variables» : List String) (distinct : «variables».Nodup)
    (complete : «variables».toFinset=rowVars newIndex) :
    currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex) «variables»
      (fun _ => 0) oldIndex=
      if oldIndex<newIndex then ((rowVars newIndex)∩(rowVars oldIndex)).card else 0 := by
  rw [current_xor_source_overlap_counts_filter rowVars newIndex «variables» (fun _ => 0) oldIndex distinct]
  have filtered : «variables».toFinset.filter (fun «variable» => «variable»∈rowVars oldIndex)=
      rowVars newIndex∩rowVars oldIndex := by
    rw [complete]
    ext «variable»
    simp
  rw [filtered,Nat.zero_add]

theorem current_xor_source_counted_pair_true (rowVars : Nat → Finset String)
    (newIndex oldIndex : Nat) («variables» : List String) (distinct : «variables».Nodup)
    (complete : «variables».toFinset=rowVars newIndex) (prior : oldIndex<newIndex) :
    currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
      (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
        «variables» (fun _ => 0) oldIndex)=some true ↔
      (rowVars oldIndex).card<(rowVars newIndex).card ∧
      (rowVars oldIndex).card<2*((rowVars newIndex)∩(rowVars oldIndex)).card := by
  rw [current_xor_source_overlap_counts_complete rowVars newIndex oldIndex «variables» distinct complete,
    ite_eq_left prior]
  exact current_xor_overlap_pair_direction_true _ _ _

theorem current_xor_source_counted_pair_false (rowVars : Nat → Finset String)
    (newIndex oldIndex : Nat) («variables» : List String) (distinct : «variables».Nodup)
    (complete : «variables».toFinset=rowVars newIndex) (prior : oldIndex<newIndex) :
    currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
      (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
        «variables» (fun _ => 0) oldIndex)=some false ↔
      (rowVars newIndex).card<(rowVars oldIndex).card ∧
      (rowVars newIndex).card<2*((rowVars newIndex)∩(rowVars oldIndex)).card := by
  rw [current_xor_source_overlap_counts_complete rowVars newIndex oldIndex «variables» distinct complete,
    ite_eq_left prior]
  exact current_xor_overlap_pair_direction_false _ _ _

end CryptoQUBO
