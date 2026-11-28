module
public import CryptoQUBO.CurrentXorSupportNormalization
public import Mathlib.Data.Finset.SymmDiff
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

def currentAffineRowTruth (row : Finset String × Bool) (value : String → Bool) : Prop :=
  currentXorSetParity row.1 value=row.2

def currentAffineSystemTruth (rows : List (Finset String × Bool))
    (value : String → Bool) : Prop := ∀ row∈rows,currentAffineRowTruth row value

def currentAffineAddRows (row pivot : Finset String × Bool) : Finset String × Bool :=
  (row.1 ∆ pivot.1,Bool.xor row.2 pivot.2)

def currentAffineEliminate (name : String) (pivot : Finset String × Bool)
    (remaining : List (Finset String × Bool)) : List (Finset String × Bool) :=
  remaining.map (fun row => if name∈row.1 then currentAffineAddRows row pivot else row)

theorem current_xor_set_symmDiff_parity (left right : Finset String) (value : String → Bool) :
    currentXorSetParity (left ∆ right) value=
      Bool.xor (currentXorSetParity left value) (currentXorSetParity right value) := by
  have := currentXorCommutative
  have := currentXorAssociative
  have hu : (left ∆ right)∪(left∩right)=left∪right := by
    ext name
    simp only [Finset.mem_union,Finset.mem_inter,Finset.mem_symmDiff]
    tauto
  have hi : (left ∆ right)∩(left∩right)=∅ := by
    ext name
    simp only [Finset.mem_inter,Finset.mem_symmDiff,Finset.notMem_empty,iff_false]
    tauto
  have h0 := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left ∆ right) (s₂ := left∩right) (b₁ := false) (b₂ := false)
  have h1 := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left) (s₂ := right) (b₁ := false) (b₂ := false)
  rw [hu,hi,Finset.fold_empty,Bool.xor_false] at h0
  rw [h0] at h1
  simpa only [Bool.xor_assoc,Bool.xor_self,Bool.xor_false,currentXorSetParity] using h1

theorem current_affine_row_addition (row pivot : Finset String × Bool)
    (value : String → Bool) (hp : currentAffineRowTruth pivot value) :
    currentAffineRowTruth (currentAffineAddRows row pivot) value ↔
      currentAffineRowTruth row value := by
  unfold currentAffineRowTruth currentAffineAddRows at *
  dsimp only at *
  rw [current_xor_set_symmDiff_parity,hp]
  cases currentXorSetParity row.1 value <;> cases row.2 <;> cases pivot.2 <;> decide

theorem current_xor_set_update_absent (support : Finset String) (name : String)
    (h : name∉support) (value : String → Bool) (b : Bool) :
    currentXorSetParity support (Function.update value name b)=currentXorSetParity support value := by
  have := currentXorCommutative
  have := currentXorAssociative
  unfold currentXorSetParity
  apply Finset.fold_congr
  intro other ho
  have hn : other≠name := by
    intro he
    apply h
    simpa [he] using ho
  exact Function.update_of_ne hn b value

theorem current_affine_elimination_absent (name : String) (pivot : Finset String × Bool)
    (hp : name∈pivot.1) (remaining : List (Finset String × Bool)) :
    ∀ row∈currentAffineEliminate name pivot remaining,name∉row.1 := by
  intro row hr
  obtain ⟨old,_,rfl⟩ := List.mem_map.mp hr
  by_cases ho : name∈old.1
  · simp [ho,currentAffineAddRows,Finset.mem_symmDiff,hp]
  · simp [ho]

theorem current_affine_system_update_absent (rows : List (Finset String × Bool))
    (name : String) (h : ∀ row∈rows,name∉row.1) (value : String → Bool) (b : Bool) :
    currentAffineSystemTruth rows (Function.update value name b) ↔
      currentAffineSystemTruth rows value := by
  constructor <;> intro hh row hr
  · have he := current_xor_set_update_absent row.1 name (h row hr) value b
    simpa only [currentAffineRowTruth,he] using hh row hr
  · have he := current_xor_set_update_absent row.1 name (h row hr) value b
    simpa only [currentAffineRowTruth,he] using hh row hr

theorem current_affine_pivot_witness (name : String) (pivot : Finset String × Bool)
    (hp : name∈pivot.1) (value : String → Bool) :
    ∃ b,currentAffineRowTruth pivot (Function.update value name b) := by
  have := currentXorCommutative
  have := currentXorAssociative
  have he (w : String → Bool) : currentXorSetParity pivot.1 w=
      Bool.xor (w name) (currentXorSetParity (pivot.1.erase name) w) := by
    conv_lhs => rw [← Finset.insert_erase hp]
    exact Finset.fold_insert (op := Bool.xor) (Finset.notMem_erase name pivot.1)
  refine ⟨Bool.xor pivot.2 (currentXorSetParity (pivot.1.erase name) value),?_⟩
  rw [currentAffineRowTruth,he,Function.update_self,
    current_xor_set_update_absent _ name (Finset.notMem_erase _ _)]
  cases pivot.2 <;> cases currentXorSetParity (pivot.1.erase name) value <;> rfl

theorem current_affine_eliminate_step (name : String) (pivot : Finset String × Bool)
    (hp : name∈pivot.1) (remaining : List (Finset String × Bool))
    (value : String → Bool) :
    (∃ b,currentAffineSystemTruth (pivot::remaining) (Function.update value name b)) ↔
      currentAffineSystemTruth (currentAffineEliminate name pivot remaining) value := by
  have ha := current_affine_elimination_absent name pivot hp remaining
  constructor
  · rintro ⟨b,h⟩
    apply (current_affine_system_update_absent _ name ha value b).mp
    intro row hr
    obtain ⟨old,ho,rfl⟩ := List.mem_map.mp hr
    have hpv := h pivot (by simp)
    have hov := h old (by simp [ho])
    by_cases hn : name∈old.1
    · simpa [hn] using (current_affine_row_addition old pivot _ hpv).mpr hov
    · simpa [hn] using hov
  · intro h
    obtain ⟨b,hpiv⟩ := current_affine_pivot_witness name pivot hp value
    refine ⟨b,?_⟩
    intro row hr
    rcases List.mem_cons.mp hr with he|he
    · simpa [he] using hpiv
    · have hc := (current_affine_system_update_absent _ name ha value b).mpr h
      have hm := hc (if name∈row.1 then currentAffineAddRows row pivot else row)
        (List.mem_map.mpr ⟨row,he,rfl⟩)
      by_cases hn : name∈row.1
      · exact (current_affine_row_addition row pivot _ hpiv).mp (by simpa [hn] using hm)
      · simpa [hn] using hm

inductive CurrentAffineProjectionTrace :
    List String → List (Finset String × Bool) → List (Finset String × Bool) → Prop where
  | done : ∀ rows,CurrentAffineProjectionTrace [] rows rows
  | absent : ∀ (name : String) (hidden : List String) (rows after : List (Finset String × Bool)),
      (∀ row∈rows,name∉row.1) → CurrentAffineProjectionTrace hidden rows after →
      CurrentAffineProjectionTrace (name::hidden) rows after
  | pivot : ∀ (name : String) (hidden : List String)
      (before : List (Finset String × Bool)) (pivot : Finset String × Bool)
      (remaining after : List (Finset String × Bool)),
      name∈pivot.1 → before.Perm (pivot::remaining) →
      CurrentAffineProjectionTrace hidden (currentAffineEliminate name pivot remaining) after →
      CurrentAffineProjectionTrace (name::hidden) before after

def currentAffineExists (hidden : List String) (rows : List (Finset String × Bool))
    (value : String → Bool) : Prop :=
  ∃ original,(∀ name,name∉hidden → original name=value name) ∧
    currentAffineSystemTruth rows original

theorem current_affine_projection_trace_correct
    (hidden : List String) (before after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden before after) (value : String → Bool) :
    currentAffineExists hidden before value ↔ currentAffineSystemTruth after value := by
  induction trace with
  | done rows =>
    constructor
    · rintro ⟨original,hframe,htruth⟩
      have he : original=value := by funext name;exact hframe name (by simp)
      simpa [he] using htruth
    · intro h
      exact ⟨value,fun _ _ => rfl,h⟩
  | absent name hidden rows after ha ht ih =>
    constructor
    · rintro ⟨original,hframe,htruth⟩
      apply ih.mp
      refine ⟨Function.update original name (value name),?_,?_⟩
      · intro other ho
        by_cases he : other=name
        · subst other
          exact Function.update_self _ _ _
        · rw [Function.update_of_ne he]
          exact hframe other (by simp [he,ho])
      · exact (current_affine_system_update_absent rows name ha original _).mpr htruth
    · intro h
      obtain ⟨original,hframe,htruth⟩ := ih.mpr h
      exact ⟨original,fun other ho => hframe other (fun hm => ho (by simp [hm])),htruth⟩
  | pivot name hidden before pivot remaining after hp perm ht ih =>
    constructor
    · rintro ⟨original,hframe,htruth⟩
      have hpre : currentAffineSystemTruth (pivot::remaining) original := by
        intro row hr
        exact htruth row (perm.mem_iff.mpr hr)
      have hpost : currentAffineSystemTruth (currentAffineEliminate name pivot remaining) original := by
        apply (current_affine_eliminate_step name pivot hp remaining original).mp
        exact ⟨original name,by simpa only [Function.update_eq_self] using hpre⟩
      apply ih.mp
      refine ⟨Function.update original name (value name),?_,?_⟩
      · intro other ho
        by_cases he : other=name
        · subst other
          exact Function.update_self _ _ _
        · rw [Function.update_of_ne he]
          exact hframe other (by simp [he,ho])
      · exact (current_affine_system_update_absent _ name
          (current_affine_elimination_absent name pivot hp remaining) original _).mpr hpost
    · intro h
      obtain ⟨original,hframe,hpost⟩ := ih.mpr h
      obtain ⟨b,hpre⟩ := (current_affine_eliminate_step name pivot hp remaining original).mpr hpost
      refine ⟨Function.update original name b,?_,?_⟩
      · intro other ho
        have hn : other≠name := by intro he;subst other;simp at ho
        rw [Function.update_of_ne hn]
        exact hframe other (fun hm => ho (by simp [hm]))
      · intro row hr
        exact hpre row (perm.mem_iff.mp hr)

def currentAffineCleanup : List (Finset String × Bool) → List (Finset String × Bool) →
    List (Finset String × Bool)
  | [],seen => seen
  | row::rest,seen =>
    if row.1=∅ then
      if row.2 then [(∅,true)] else currentAffineCleanup rest seen
    else if seen.any (fun old => old.1==row.1 && old.2!=row.2) then [(∅,true)]
    else if seen.any (fun old => old.1==row.1) then currentAffineCleanup rest seen
    else currentAffineCleanup rest (seen++[row])

theorem current_affine_cleanup_correct (rows seen : List (Finset String × Bool))
    (value : String → Bool) :
    currentAffineSystemTruth (currentAffineCleanup rows seen) value ↔
      currentAffineSystemTruth (seen++rows) value := by
  have hfalse : ¬currentAffineSystemTruth [(∅,true)] value := by
    simp [currentAffineSystemTruth,currentAffineRowTruth,currentXorSetParity]
  induction rows generalizing seen with
  | nil => simp [currentAffineCleanup]
  | cons row rest ih =>
    have split : currentAffineSystemTruth (seen++row::rest) value ↔
        currentAffineSystemTruth seen value ∧ currentAffineRowTruth row value ∧
          currentAffineSystemTruth rest value := by
      constructor
      · intro h
        exact ⟨fun r hr => h r (by simp [hr]),h row (by simp),fun r hr => h r (by simp [hr])⟩
      · rintro ⟨hseen,hrow,hrest⟩ r hr
        rcases List.mem_append.mp hr with hr|hr
        · exact hseen r hr
        · rcases List.mem_cons.mp hr with he|he
          · simpa [he] using hrow
          · exact hrest r he
    rw [currentAffineCleanup]
    split_ifs with he hp hop hs
    · have hn : ¬currentAffineRowTruth row value := by
        simp [currentAffineRowTruth,he,currentXorSetParity,hp]
      simp [hfalse,split,hn]
    · have ht : currentAffineRowTruth row value := by
        have hpfalse : row.2=false := by simpa using hp
        simp [currentAffineRowTruth,he,hpfalse,currentXorSetParity]
      refine (ih seen).trans ?_
      constructor
      · intro h
        exact split.mpr ⟨fun r hr => h r (by simp [hr]),ht,fun r hr => h r (by simp [hr])⟩
      · intro h r hr
        obtain ⟨hseen,_,hrest⟩ := split.mp h
        rcases List.mem_append.mp hr with hr|hr
        · exact hseen r hr
        · exact hrest r hr
    · obtain ⟨old,hm,hmatch,hneq⟩ : ∃ old∈seen,old.1=row.1 ∧ old.2≠row.2 := by
        simpa only [List.any_eq_true,Bool.and_eq_true,beq_iff_eq,bne_iff_ne] using hop
      have hn : ¬currentAffineSystemTruth (seen++row::rest) value := by
        intro ht
        obtain ⟨hseen,hrow,_⟩ := split.mp ht
        have hold := hseen old hm
        unfold currentAffineRowTruth at hold hrow
        rw [hmatch,hrow] at hold
        exact hneq hold.symm
      simp [hfalse,hn]
    · obtain ⟨old,hm,hmatch⟩ : ∃ old∈seen,old.1=row.1 := by
        simpa only [List.any_eq_true,beq_iff_eq] using hs
      have heq : old.2=row.2 := by
        by_contra hn
        apply hop
        simpa only [List.any_eq_true,Bool.and_eq_true,beq_iff_eq,bne_iff_ne] using
          (show ∃ other∈seen,other.1=row.1 ∧ other.2≠row.2 from ⟨old,hm,hmatch,hn⟩)
      have hrow : currentAffineSystemTruth seen value → currentAffineRowTruth row value := by
        intro ht
        have hold := ht old hm
        simpa only [currentAffineRowTruth,hmatch,heq] using hold
      refine (ih seen).trans ?_
      rw [split]
      constructor
      · intro ht
        have hseen : currentAffineSystemTruth seen value := fun old hm => ht old (by simp [hm])
        exact ⟨hseen,hrow hseen,fun old hm => ht old (by simp [hm])⟩
      · rintro ⟨hseen,_,hrest⟩ old hm
        rcases List.mem_append.mp hm with hm|hm
        · exact hseen old hm
        · exact hrest old hm
    · have heq : (seen++[row])++rest=seen++row::rest := by simp
      simpa only [heq] using ih (seen++[row])

theorem current_affine_projected_system_complete
    (hidden : List String) (before after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden before after) (value : String → Bool) :
    currentAffineSystemTruth (currentAffineCleanup after []) value ↔
      ∃ original,(∀ name,name∉hidden → original name=value name) ∧
        currentAffineSystemTruth before original := by
  rw [current_affine_cleanup_correct]
  simpa only [List.nil_append,currentAffineExists] using
    (current_affine_projection_trace_correct hidden before after trace value).symm

theorem current_affine_serialized_pivot_relation (row : Finset String × Bool)
    (pivot : String) (hp : pivot∈row.1) (inputs : List String)
    (hn : inputs.Nodup) (hs : inputs.toFinset=row.1.erase pivot) (value : String → Bool) :
    currentAffineRowTruth row value ↔
      value pivot=Bool.xor row.2 (currentXorListParity inputs value) := by
  have := currentXorCommutative
  have := currentXorAssociative
  have he : currentXorSetParity row.1 value=
      Bool.xor (value pivot) (currentXorSetParity (row.1.erase pivot) value) := by
    conv_lhs => rw [← Finset.insert_erase hp]
    exact Finset.fold_insert (op := Bool.xor) (Finset.notMem_erase pivot row.1)
  rw [currentAffineRowTruth,he,← hs,current_xor_nodup_enumeration_parity inputs hn value]
  cases value pivot <;> cases row.2 <;> cases currentXorListParity inputs value <;> decide

end CryptoQUBO
