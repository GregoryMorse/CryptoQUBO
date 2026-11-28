module
public import CryptoQUBO.CurrentCnfNormalizedResidualTotal
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFormmapRemoveGroup : List (List Int) → List (List Int) → List (List Int)
  | rows,[] => rows
  | rows,row::group => cnfFormmapRemoveGroup (rows.erase row) group

def CnfFormmapRemovalValid : List (List Int) → List (List Int) → Prop
  | _,[] => True
  | rows,row::group => row∈rows ∧ CnfFormmapRemovalValid (rows.erase row) group

theorem current_cnf_formmap_remove_append (rows a b : List (List Int)) :
    cnfFormmapRemoveGroup rows (a++b)=cnfFormmapRemoveGroup (cnfFormmapRemoveGroup rows a) b := by
  induction a generalizing rows with
  | nil => rfl
  | cons row rest ih => exact ih (rows.erase row)

theorem current_cnf_formmap_remove_sublist (rows group : List (List Int)) :
    (cnfFormmapRemoveGroup rows group).Sublist rows := by
  induction group generalizing rows with
  | nil => exact List.Sublist.refl _
  | cons row rest ih => exact (ih (rows.erase row)).trans List.erase_sublist

theorem current_cnf_formmap_removal_valid (rows group : List (List Int))
    (hr : rows.Nodup) (hg : group.Nodup) (hs : ∀ row∈group,row∈rows) :
    CnfFormmapRemovalValid rows group := by
  induction group generalizing rows with
  | nil => trivial
  | cons row rest ih =>
    refine ⟨hs row (by simp),ih _ (hr.erase row) hg.tail ?_⟩
    intro other hm
    apply hr.mem_erase_iff.mpr
    exact ⟨fun he => (List.nodup_cons.mp hg).1 (he ▸ hm),hs other (List.mem_cons_of_mem row hm)⟩

theorem current_cnf_formmap_remove_perm (rows group : List (List Int))
    (hv : CnfFormmapRemovalValid rows group) :
    rows.Perm (group++cnfFormmapRemoveGroup rows group) := by
  induction group generalizing rows with
  | nil => exact List.Perm.refl _
  | cons row rest ih =>
    exact (List.perm_cons_erase hv.1).trans (List.Perm.cons row (ih _ hv.2))

theorem current_cnf_formmap_remove_truth (rows group : List (List Int))
    (hv : CnfFormmapRemovalValid rows group) (x : Nat → Bool) :
    (∀ row∈rows,cnfSignedTruth row x=true) ↔
      (∀ row∈group,cnfSignedTruth row x=true) ∧
      (∀ row∈cnfFormmapRemoveGroup rows group,cnfSignedTruth row x=true) := by
  have hp := current_cnf_formmap_remove_perm rows group hv
  constructor
  · intro h
    exact ⟨fun row hm => h row (hp.mem_iff.mpr (List.mem_append_left _ hm)),
      fun row hm => h row (hp.mem_iff.mpr (List.mem_append_right _ hm))⟩
  · rintro ⟨hg,hr⟩ row hm
    rcases List.mem_append.mp (hp.mem_iff.mp hm) with he | he
    · exact hg row he
    · exact hr row he

end CryptoQUBO
