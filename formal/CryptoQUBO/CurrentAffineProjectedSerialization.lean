module
public import CryptoQUBO.CurrentAffineSparseScheduler
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentAffineForgetPreferred (rows : List (Finset String × Bool × Option String)) :
    List (Finset String × Bool) := rows.map (fun row => (row.1,row.2.1))

/-- Ordered unique-dictionary values; the stored preferred pivot is carried unchanged. -/
def currentAffineUniqueRows : List (Finset String × Bool × Option String) →
    List (Finset String × Bool × Option String) → List (Finset String × Bool × Option String)
  | [],seen => seen
  | row::rest,seen =>
    if row.1=∅ then
      if row.2.1 then [(∅,true,none)] else currentAffineUniqueRows rest seen
    else if seen.any (fun old => old.1==row.1 && old.2.1!=row.2.1) then [(∅,true,none)]
    else if seen.any (fun old => old.1==row.1) then currentAffineUniqueRows rest seen
    else currentAffineUniqueRows rest (seen++[row])

theorem current_affine_unique_forget (rows seen : List (Finset String × Bool × Option String)) :
    currentAffineForgetPreferred (currentAffineUniqueRows rows seen)=
      currentAffineCleanup (currentAffineForgetPreferred rows) (currentAffineForgetPreferred seen) := by
  induction rows generalizing seen with
  | nil => rfl
  | cons row rest ih =>
    have append : currentAffineForgetPreferred (seen++[row])=
        currentAffineForgetPreferred seen++[(row.1,row.2.1)] := by
      simp only [currentAffineForgetPreferred,List.map_append,List.map_singleton]
    simp only [currentAffineUniqueRows,currentAffineForgetPreferred,List.map_cons,
      currentAffineCleanup,List.any_map,Function.comp_def]
    split_ifs <;> simp_all only [currentAffineForgetPreferred,List.map_cons,List.map_nil]

theorem current_affine_unique_key_membership (seen : List (Finset String × Bool × Option String))
    (support : Finset String) :
    seen.any (fun old => old.1==support)=true ↔ support∈seen.map Prod.fst := by
  simp only [List.any_eq_true,List.mem_map,beq_iff_eq]

theorem current_affine_unique_lookup_value (seen : List (Finset String × Bool × Option String))
    (unique : (seen.map Prod.fst).Nodup) (stored : Finset String × Bool × Option String)
    (member : stored∈seen) (parity : Bool) :
    seen.any (fun old => old.1==stored.1 && old.2.1!=parity)=true ↔ stored.2.1≠parity := by
  simp only [List.any_eq_true,Bool.and_eq_true,beq_iff_eq,bne_iff_ne]
  constructor
  · rintro ⟨old,ho,hkey,hneq⟩
    have eq : old=stored := List.inj_on_of_nodup_map unique ho member hkey
    simpa only [eq] using hneq
  · intro h
    exact ⟨stored,member,rfl,h⟩

theorem current_affine_unique_keys (rows seen : List (Finset String × Bool × Option String))
    (unique : (seen.map Prod.fst).Nodup) :
    ((currentAffineUniqueRows rows seen).map Prod.fst).Nodup := by
  induction rows generalizing seen with
  | nil => exact unique
  | cons row rest ih =>
    rw [currentAffineUniqueRows]
    split_ifs with empty parity opposite duplicate
    · simp
    · exact ih seen unique
    · simp
    · exact ih seen unique
    · apply ih (seen++[row])
      have absent : row.1∉seen.map Prod.fst := by
        intro h
        exact duplicate ((current_affine_unique_key_membership seen row.1).mpr h)
      rw [List.map_append,List.map_singleton]
      apply List.nodup_append.mpr
      refine ⟨unique,by simp,?_⟩
      intro a ha b hb eq
      have he : b=row.1 := List.mem_singleton.mp hb
      exact absent ((eq.trans he) ▸ ha)


inductive CurrentAffineProjectedOpcode where
  | constant : Bool → CurrentAffineProjectedOpcode
  | xorRow : String → List String → Bool → CurrentAffineProjectedOpcode

def currentAffineProjectedOpcodeTruth (opcode : CurrentAffineProjectedOpcode)
    (value : String → Bool) : Prop :=
  match opcode with
  | .constant parity => parity=false
  | .xorRow output inputs parity => value output=Bool.xor parity (currentXorListParity inputs value)

def currentAffineProjectedTruth (opcodes : List CurrentAffineProjectedOpcode)
    (value : String → Bool) : Prop := ∀ opcode∈opcodes,currentAffineProjectedOpcodeTruth opcode value

/-- Any total ordering represents source min/sort policy; validity never depends on its choice. -/
def currentAffineSerializeProjected (order : LinearOrder String)
    (row : Finset String × Bool × Option String) : List CurrentAffineProjectedOpcode :=
  letI := order
  if nonempty : row.1.Nonempty then
    let output := match row.2.2 with
      | some preferred => if preferred∈row.1 then preferred else row.1.min' nonempty
      | none => row.1.min' nonempty
    [.xorRow output ((row.1.erase output).sort (· ≤ ·)) row.2.1]
  else if row.2.1 then [.constant true] else []

theorem current_affine_projected_output_member (order : LinearOrder String)
    (support : Finset String) (preferred : Option String) (nonempty : support.Nonempty) :
    (match preferred with
      | some output => if output∈support then output else @Finset.min' String order support nonempty
      | none => @Finset.min' String order support nonempty)∈support := by
  let _ : LinearOrder String := order
  cases preferred with
  | none => exact support.min'_mem nonempty
  | some output =>
    dsimp only
    split_ifs with h
    · exact h
    · exact support.min'_mem nonempty

theorem current_affine_projected_serialization (order : LinearOrder String)
    (row : Finset String × Bool × Option String) (value : String → Bool) :
    currentAffineProjectedTruth (currentAffineSerializeProjected order row) value ↔
      currentAffineRowTruth (row.1,row.2.1) value := by
  let _ : LinearOrder String := order
  unfold currentAffineSerializeProjected
  dsimp only
  split_ifs with nonempty parity
  · let output := match row.2.2 with
      | some preferred => if preferred∈row.1 then preferred else row.1.min' nonempty
      | none => row.1.min' nonempty
    have member : output∈row.1 := current_affine_projected_output_member order row.1 row.2.2 nonempty
    have hn := (row.1.erase output).sort_nodup (· ≤ ·)
    have hs := (row.1.erase output).sort_toFinset (· ≤ ·)
    have proof := current_affine_serialized_pivot_relation (row.1,row.2.1) output member _ hn hs value
    simpa only [currentAffineProjectedTruth,List.mem_singleton,forall_eq,
      currentAffineProjectedOpcodeTruth] using proof.symm
  · have empty : row.1=∅ := Finset.not_nonempty_iff_eq_empty.mp nonempty
    simp [currentAffineProjectedTruth,currentAffineProjectedOpcodeTruth,currentAffineRowTruth,
      empty,parity,currentXorSetParity]
  · have empty : row.1=∅ := Finset.not_nonempty_iff_eq_empty.mp nonempty
    have hp : row.2.1=false := by simpa using parity
    simp [currentAffineProjectedTruth,currentAffineRowTruth,empty,hp,currentXorSetParity]

theorem current_affine_projected_rows_serialization (order : LinearOrder String)
    (rows : List (Finset String × Bool × Option String)) (value : String → Bool) :
    currentAffineProjectedTruth (rows.flatMap (currentAffineSerializeProjected order)) value ↔
      currentAffineSystemTruth (currentAffineForgetPreferred rows) value := by
  constructor
  · intro h row hr
    obtain ⟨original,ho,rfl⟩ := List.mem_map.mp hr
    apply (current_affine_projected_serialization order original value).mp
    intro opcode hop
    exact h opcode (List.mem_flatMap.mpr ⟨original,ho,hop⟩)
  · intro h opcode hop
    obtain ⟨row,hr,he⟩ := List.mem_flatMap.mp hop
    apply (current_affine_projected_serialization order row value).mpr _ opcode he
    exact h _ (List.mem_map.mpr ⟨row,hr,rfl⟩)

def currentAffineProjectedReturn (order : LinearOrder String)
    (preferences : Nat → Option String) (rows : List (Nat × (Finset String × Bool))) :
    List CurrentAffineProjectedOpcode :=
  (currentAffineUniqueRows (rows.map (fun entry =>
    (entry.2.1,entry.2.2,preferences entry.1))) []).flatMap (currentAffineSerializeProjected order)

theorem current_affine_projected_return_correct (order : LinearOrder String)
    (preferences : Nat → Option String) (rows : List (Nat × (Finset String × Bool)))
    (value : String → Bool) :
    currentAffineProjectedTruth (currentAffineProjectedReturn order preferences rows) value ↔
      currentAffineSystemTruth (currentAffineCleanup (rows.map Prod.snd) []) value := by
  rw [currentAffineProjectedReturn,current_affine_projected_rows_serialization,
    current_affine_unique_forget]
  simp only [currentAffineForgetPreferred,List.map_map,List.map_nil,Function.comp_def]

/-- Complete total typed corrected projector, including emitted opcodes and retained relations. -/
theorem current_affine_protected_projector_complete {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (value : String → Bool) :
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original,(∀ name,name∉hidden → original name=value name) ∧
      (∀ name,name∈protectedNames → original name=value name) ∧
      currentAffineRetainedTruth relations original ∧ currentAffineSystemTruth before original := by
  dsimp only
  rw [current_affine_projected_return_correct]
  exact current_affine_sparse_scheduler_retained variableScore pivotScore groups referenced
    protectedNames relations before value

end CryptoQUBO
