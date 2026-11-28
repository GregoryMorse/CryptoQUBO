module
public import CryptoQUBO.CurrentCnfCommonFamilyWitness
public import CryptoQUBO.CurrentCnfCommonExcludedTags
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_filtered_find_conjunction (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (x : Nat → Bool) :
    (∀ group∈cnfCommonFilteredFind original excluded,∀ row∈group.2,cnfSignedTruth row x=true) ↔
    ∀ row∈original,cnfSignedTautology row=false → row.length=3 → excluded row=false →
      cnfSignedTruth row x=true := by
  constructor
  · intro h row hr ht hn he
    obtain ⟨group,hg,hm⟩ := (current_cnf_common_filtered_find_coverage original excluded hd hl row).mp
      ⟨hr,ht,hn,he⟩
    exact h group hg row hm
  · intro h group hg row hm
    obtain ⟨hr,ht,hn,he⟩ := (current_cnf_common_filtered_find_coverage original excluded hd hl row).mpr
      ⟨group,hg,hm⟩
    exact h row hr ht hn he

theorem current_cnf_common_tagged_find_conjunction (original : List (List Int))
    (groups : List (List (List Int))) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (x : Nat → Bool) :
    (∀ group∈cnfCommonFilteredFind original (cnfCommonTaggedExcluded groups),
      ∀ row∈group.2,cnfSignedTruth row x=true) ↔
    ∀ row∈original,row.length=3 → cnfSignedTruth row x=true := by
  rw [current_cnf_common_tagged_excluded_false]
  rw [current_cnf_common_filtered_find_conjunction original (fun _ => false) hd hl x]
  constructor
  · intro h row hr hn
    cases ht : cnfSignedTautology row with
    | false => exact h row hr ht hn rfl
    | true => exact current_cnf_signed_tautology_truth row x ht
  · intro h row hr _ hn _
    exact h row hr hn

theorem current_cnf_common_tagged_find_residual_conjunction (original : List (List Int))
    (groups : List (List (List Int))) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (x : Nat → Bool) :
    ((∀ group∈cnfCommonFilteredFind original (cnfCommonTaggedExcluded groups),
      ∀ row∈group.2,cnfSignedTruth row x=true) ∧
      (∀ row∈original,row.length≠3 → cnfSignedTruth row x=true)) ↔
    ∀ row∈original,cnfSignedTruth row x=true := by
  rw [current_cnf_common_tagged_find_conjunction original groups hd hl x]
  constructor
  · rintro ⟨ht,hr⟩ row hm
    by_cases hn : row.length=3
    · exact ht row hm hn
    · exact hr row hm hn
  · intro h
    exact ⟨fun row hr _ => h row hr,fun row hr _ => h row hr⟩

end CryptoQUBO
