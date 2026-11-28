module
public import CryptoQUBO.CurrentAffineSourceExpansion
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Ordered outputs, ordered inputs, and the relation on their Boolean values. -/
def CurrentAffineRetainedRelation :=
  List String × List String × (List Bool → List Bool → Prop)

def currentAffineRetainedNames (relations : List CurrentAffineRetainedRelation) : List String :=
  relations.flatMap (fun relation => relation.1 ++ relation.2.1)

def currentAffineRetainedTruth (relations : List CurrentAffineRetainedRelation)
    (value : String → Bool) : Prop :=
  ∀ relation∈relations,relation.2.2 (relation.1.map value) (relation.2.1.map value)

/-- Exact whole-group v4 override of the original referenced/unprotectedNames filter. -/
def currentAffineRetainedGroup (outputs referenced protectedNames retained : List String) : List String :=
  if outputs.any (fun name => retained.contains name) then []
  else outputs.filter (fun name => referenced.contains name && !protectedNames.contains name)

def currentAffineRetainedHidden (groups : List (List String))
    (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation) : List String :=
  groups.flatMap (fun outputs =>
    currentAffineRetainedGroup outputs referenced protectedNames (currentAffineRetainedNames relations))

theorem current_affine_retained_whole_group (outputs referenced protectedNames retained : List String)
    (name : String) (ho : name∈outputs) (hr : name∈retained) :
    currentAffineRetainedGroup outputs referenced protectedNames retained=[] := by
  unfold currentAffineRetainedGroup
  have h : outputs.any (fun name => retained.contains name)=true := by
    exact List.any_eq_true.mpr ⟨name,ho,by simpa using hr⟩
  rw [ite_eq_left h]

theorem current_affine_retained_group_frame (outputs referenced protectedNames retained : List String)
    (name : String) (h : name∈currentAffineRetainedGroup outputs referenced protectedNames retained) :
    name∈outputs ∧ name∈referenced ∧ name∉protectedNames ∧ name∉retained := by
  unfold currentAffineRetainedGroup at h
  split at h
  · simp at h
  · rename_i guard
    obtain ⟨ho,hf⟩ := List.mem_filter.mp h
    have hf' : name∈referenced ∧ name∉protectedNames := by simpa using hf
    refine ⟨ho,hf'.1,hf'.2,?_⟩
    intro hr
    have ht := List.any_eq_true.mpr ⟨name,ho,show retained.contains name=true by simpa using hr⟩
    exact guard ht

theorem current_affine_retained_hidden_frame (groups : List (List String))
    (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (name : String) (h : name∈currentAffineRetainedHidden groups referenced protectedNames relations) :
    name∉protectedNames ∧ name∉currentAffineRetainedNames relations := by
  obtain ⟨outputs,_,hm⟩ := List.mem_flatMap.mp h
  exact (current_affine_retained_group_frame outputs referenced protectedNames _ name hm).2.2

theorem current_affine_retained_relation_names (relations : List CurrentAffineRetainedRelation)
    (relation : CurrentAffineRetainedRelation) (hr : relation∈relations) (name : String)
    (hn : name∈relation.1 ∨ name∈relation.2.1) : name∈currentAffineRetainedNames relations := by
  exact List.mem_flatMap.mpr ⟨relation,hr,List.mem_append.mpr hn⟩

theorem current_affine_retained_truth_frame (relations : List CurrentAffineRetainedRelation)
    (original value : String → Bool)
    (frame : ∀ name,name∈currentAffineRetainedNames relations → original name=value name) :
    currentAffineRetainedTruth relations original ↔ currentAffineRetainedTruth relations value := by
  have equal : ∀ relation∈relations,
      relation.1.map original=relation.1.map value ∧
      relation.2.1.map original=relation.2.1.map value := by
    intro relation hr
    constructor
    · apply List.map_congr_left
      intro name hn
      exact frame name (current_affine_retained_relation_names relations relation hr name (Or.inl hn))
    · apply List.map_congr_left
      intro name hn
      exact frame name (current_affine_retained_relation_names relations relation hr name (Or.inr hn))
  constructor <;> intro truth relation hr
  · rw [←(equal relation hr).1,←(equal relation hr).2]
    exact truth relation hr
  · rw [(equal relation hr).1,(equal relation hr).2]
    exact truth relation hr

theorem current_affine_retained_projection_complete (groups : List (List String))
    (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (hidden : List String) (selected : ∀ name,name∈hidden ↔
      name∈currentAffineRetainedHidden groups referenced protectedNames relations)
    (before after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden before after)
    (value : String → Bool) :
    (currentAffineRetainedTruth relations value ∧
      currentAffineSystemTruth (currentAffineCleanup after []) value) ↔
    ∃ original,
      (∀ name,name∉hidden → original name=value name) ∧
      (∀ name,name∈protectedNames → original name=value name) ∧
      currentAffineRetainedTruth relations original ∧ currentAffineSystemTruth before original := by
  have disjoint : ∀ name,name∈hidden → name∉protectedNames ∧
      name∉currentAffineRetainedNames relations := by
    intro name hn
    exact current_affine_retained_hidden_frame groups referenced protectedNames relations name ((selected name).mp hn)
  constructor
  · rintro ⟨retained,projected⟩
    obtain ⟨original,frame,truth⟩ :=
      (current_affine_projected_system_complete _ before after trace value).mp projected
    have foreign : ∀ name,name∈currentAffineRetainedNames relations → original name=value name := by
      intro name hn
      exact frame name (fun hidden => (disjoint name hidden).2 hn)
    refine ⟨original,frame,?_,(current_affine_retained_truth_frame relations original value foreign).mpr retained,truth⟩
    intro name hp
    exact frame name (fun hidden => (disjoint name hidden).1 hp)
  · rintro ⟨original,frame,_,retained,truth⟩
    have foreign : ∀ name,name∈currentAffineRetainedNames relations → original name=value name := by
      intro name hn
      exact frame name (fun hidden => (disjoint name hidden).2 hn)
    exact ⟨(current_affine_retained_truth_frame relations original value foreign).mp retained,
      (current_affine_projected_system_complete _ before after trace value).mpr ⟨original,frame,truth⟩⟩

/-- Key deletion and the in-place sparse row updates, ignoring semantically irrelevant preferred pivots. -/
def currentAffineSparseStep (name : String) (key : Nat) (pivot : Finset String × Bool)
    (rows : List (Nat × (Finset String × Bool))) : List (Nat × (Finset String × Bool)) :=
  (rows.filter (fun entry => entry.1 != key)).map (fun entry =>
    (entry.1,if name∈entry.2.1 then currentAffineAddRows entry.2 pivot else entry.2))

theorem current_affine_sparse_pivot_perm (rows : List (Nat × (Finset String × Bool)))
    (unique : (rows.map Prod.fst).Nodup) (key : Nat) (pivot : Finset String × Bool)
    (member : (key,pivot)∈rows) :
    rows.Perm ((key,pivot)::rows.filter (fun entry => entry.1 != key)) := by
  induction rows with
  | nil => simp at member
  | cons entry rest ih =>
    have hu := List.nodup_cons.mp unique
    rcases List.mem_cons.mp member with he|hm
    · subst entry
      have filtered : rest.filter (fun entry => entry.1 != key)=rest := by
        apply List.filter_eq_self.mpr
        intro entry he
        have hn : entry.1≠key := by
          intro eq
          apply hu.1
          exact List.mem_map.mpr ⟨entry,he,eq⟩
        simpa using hn
      simp [filtered]
    · have hn : entry.1≠key := by
        intro eq
        apply hu.1
        rw [eq]
        exact List.mem_map.mpr ⟨(key,pivot),hm,rfl⟩
      have hp := (ih hu.2 hm).cons entry
      have swapped := hp.trans (List.Perm.swap (key,pivot) entry _)
      simpa [hn] using swapped

theorem current_affine_sparse_step_rows (rows : List (Nat × (Finset String × Bool)))
    (name : String) (key : Nat) (pivot : Finset String × Bool) :
    (currentAffineSparseStep name key pivot rows).map Prod.snd=
      currentAffineEliminate name pivot
        ((rows.filter (fun entry => entry.1 != key)).map Prod.snd) := by
  simp only [currentAffineSparseStep,currentAffineEliminate,List.map_map]
  rfl

/-- Every source dictionary snapshot is in insertion order with distinct integer keys. -/
inductive CurrentAffineSparseTrace : List String →
    List (Nat × (Finset String × Bool)) → List (Nat × (Finset String × Bool)) → Prop where
  | done : ∀ rows,CurrentAffineSparseTrace [] rows rows
  | absent : ∀ name hidden rows after,
      (∀ entry∈rows,name∉entry.2.1) → CurrentAffineSparseTrace hidden rows after →
      CurrentAffineSparseTrace (name::hidden) rows after
  | pivot : ∀ name hidden rows after key pivot,
      (rows.map Prod.fst).Nodup → (key,pivot)∈rows → name∈pivot.1 →
      CurrentAffineSparseTrace hidden (currentAffineSparseStep name key pivot rows) after →
      CurrentAffineSparseTrace (name::hidden) rows after

theorem current_affine_sparse_trace_projection (hidden : List String)
    (before after : List (Nat × (Finset String × Bool)))
    (trace : CurrentAffineSparseTrace hidden before after) :
    CurrentAffineProjectionTrace hidden (before.map Prod.snd) (after.map Prod.snd) := by
  induction trace with
  | done rows => exact CurrentAffineProjectionTrace.done _
  | absent name hidden rows after absent trace ih =>
    apply CurrentAffineProjectionTrace.absent name hidden _ _ _ ih
    intro row hr
    obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hr
    exact absent entry he
  | pivot name hidden rows after key pivot unique member hp trace ih =>
    apply CurrentAffineProjectionTrace.pivot name hidden _ pivot
      ((rows.filter (fun entry => entry.1 != key)).map Prod.snd) _ hp
    · exact (current_affine_sparse_pivot_perm rows unique key pivot member).map Prod.snd
    · rw [←current_affine_sparse_step_rows]
      exact ih


theorem current_affine_sparse_retained_complete (groups : List (List String))
    (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (hidden : List String) (selected : ∀ name,name∈hidden ↔
      name∈currentAffineRetainedHidden groups referenced protectedNames relations)
    (before after : List (Nat × (Finset String × Bool)))
    (trace : CurrentAffineSparseTrace hidden before after) (value : String → Bool) :
    (currentAffineRetainedTruth relations value ∧
      currentAffineSystemTruth (currentAffineCleanup (after.map Prod.snd) []) value) ↔
    ∃ original,(∀ name,name∉hidden → original name=value name) ∧
      (∀ name,name∈protectedNames → original name=value name) ∧
      currentAffineRetainedTruth relations original ∧
      currentAffineSystemTruth (before.map Prod.snd) original := by
  exact current_affine_retained_projection_complete groups referenced protectedNames relations
    hidden selected _ _ (current_affine_sparse_trace_projection hidden before after trace) value

end CryptoQUBO
