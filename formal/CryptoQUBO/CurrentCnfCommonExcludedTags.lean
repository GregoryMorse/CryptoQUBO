module
public import CryptoQUBO.CurrentCnfCommonOrientedGroups
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Explicit type tags: left is a frozenset clause payload, right a list group.
-- This proves disjoint-tag equality, not an unmodelled Python heap codec.
def cnfCommonTaggedExcluded (groups : List (List (List Int))) (row : List Int) : Bool :=
  groups.any (fun group => decide
    ((Sum.inl row : (List Int) ⊕ (List (List Int)))=Sum.inr group))

theorem current_cnf_common_tagged_excluded_false (groups : List (List (List Int))) :
    cnfCommonTaggedExcluded groups=(fun _ => false) := by
  funext row
  simp [cnfCommonTaggedExcluded]

theorem current_cnf_common_tagged_find_coverage (original : List (List Int))
    (groups : List (List (List Int))) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (row : List Int) :
    row∈original ∧ cnfSignedTautology row=false ∧ row.length=3 ↔
      ∃ group∈cnfCommonFilteredFind original (cnfCommonTaggedExcluded groups),row∈group.2 := by
  have h := current_cnf_common_filtered_find_coverage original (cnfCommonTaggedExcluded groups) hd hl row
  simpa only [current_cnf_common_tagged_excluded_false,Bool.false_eq_true,eq_self,
    and_true] using h

theorem current_cnf_common_tagged_find_independent (original : List (List Int))
    (groups leftGroups : List (List (List Int))) :
    cnfCommonFilteredFind original (cnfCommonTaggedExcluded groups)=
      cnfCommonFilteredFind original (cnfCommonTaggedExcluded leftGroups) := by
  rw [current_cnf_common_tagged_excluded_false,current_cnf_common_tagged_excluded_false]

theorem current_cnf_common_tagged_group_orientation (original : List (List Int))
    (groups : List (List (List Int))) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (group : (Nat × Nat) × List (List Int))
    (hg : group∈cnfCommonFilteredFind original (cnfCommonTaggedExcluded groups)) :
    group.1.1<group.1.2 ∧ ∀ row∈group.2,∃ out,
      cnfCommonOrientRow row group.1=some out ∧
      (∀ x,cnfSignedTruth out x=cnfSignedTruth row x) ∧
      ∃ i j k,out=[i,j,k] ∧ (i.natAbs,j.natAbs)=group.1 := by
  exact ⟨current_cnf_common_filtered_find_pair_distinct original _ hd hl group hg,
    current_cnf_common_filtered_group_orients original _ hd hl group hg⟩

end CryptoQUBO
