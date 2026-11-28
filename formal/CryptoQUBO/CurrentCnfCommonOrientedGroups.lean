module
public import CryptoQUBO.CurrentCnfCommonOrientation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonOrientRow (row : List Int) (key : Nat × Nat) : Option (List Int) :=
  match row with
  | [a,b,c] => cnfCommonOrient a b c key
  | _ => none

theorem current_cnf_common_orient_row_exists (row : List Int) (key : Nat × Nat)
    (hk : key∈cnfCommonRowKeys row) : ∃ out,cnfCommonOrientRow row key=some out := by
  have hl := current_cnf_common_row_key_arity row key hk
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  exact current_cnf_common_orient_exists a b c key hk

theorem current_cnf_common_orient_row_spec (row out : List Int) (key : Nat × Nat)
    (h : cnfCommonOrientRow row key=some out) :
    (∀ x,cnfSignedTruth out x=cnfSignedTruth row x) ∧
    (∀ lit,lit∈out ↔ lit∈row) ∧ ∃ i j k,out=[i,j,k] ∧ (i.natAbs,j.natAbs)=key := by
  cases row with
  | nil => simp [cnfCommonOrientRow] at h
  | cons a tail => cases tail with
    | nil => simp [cnfCommonOrientRow] at h
    | cons b tail => cases tail with
      | nil => simp [cnfCommonOrientRow] at h
      | cons c tail => cases tail with
        | nil => exact ⟨current_cnf_common_orient_truth a b c key out h,
            current_cnf_common_orient_members a b c key out h,
            current_cnf_common_orient_pair a b c key out h⟩
        | cons d tail => simp [cnfCommonOrientRow] at h

theorem current_cnf_common_filtered_group_orients (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    ∀ row∈group.2,∃ out,cnfCommonOrientRow row group.1=some out ∧
      (∀ x,cnfSignedTruth out x=cnfSignedTruth row x) ∧
      ∃ i j k,out=[i,j,k] ∧ (i.natAbs,j.natAbs)=group.1 := by
  intro row hr
  have hk := (current_cnf_common_filtered_find_group_shape original excluded hd hl group hg).2.2 row hr
  obtain ⟨out,ho⟩ := current_cnf_common_orient_row_exists row group.1 hk.2.2.2.2
  obtain ⟨ht,_,hp⟩ := current_cnf_common_orient_row_spec row out group.1 ho
  exact ⟨out,ho,ht,hp⟩

theorem current_cnf_common_orient_row_nodup (row out : List Int) (key : Nat × Nat)
    (h : cnfCommonOrientRow row key=some out) (hd : row.Nodup) : out.Nodup := by
  obtain ⟨_,_,i,j,k,rfl,_⟩ := current_cnf_common_orient_row_spec row out key h
  have hm := (current_cnf_common_orient_row_spec row [i,j,k] key h).2.1
  have hl : row.length=3 := by
    cases row with
    | nil => simp [cnfCommonOrientRow] at h
    | cons a tail => cases tail with
      | nil => simp [cnfCommonOrientRow] at h
      | cons b tail => cases tail with
        | nil => simp [cnfCommonOrientRow] at h
        | cons c tail => cases tail with
          | nil => rfl
          | cons d tail => simp [cnfCommonOrientRow] at h
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  rcases current_cnf_common_orient_cases a b c key [i,j,k] h with he|he|he|he|he|he <;>
    rw [he] <;> simpa [List.nodup_cons,and_assoc,and_comm,and_left_comm,ne_comm] using hd

end CryptoQUBO
