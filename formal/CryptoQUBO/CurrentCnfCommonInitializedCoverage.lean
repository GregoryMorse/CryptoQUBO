module
public import CryptoQUBO.CurrentCnfCommonKeptTernaries
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonFind (rows : List (List Int)) (excluded : List Int → Bool) :=
  cnfCommonLoop (cnfCommonKeptTernaries rows excluded) cnfCommonRowKeys
    (cnfCommonInitialState rows excluded) (cnfCommonInitialActive rows excluded)
    (cnfCommonInitialKeys rows excluded)

def cnfCommonFilteredFind (original : List (List Int)) (excluded : List Int → Bool) :=
  cnfCommonFind (cnfRemoveTautologies original) excluded

theorem current_cnf_common_kept_loop_invariant (rows : List (List Int))
    (excluded : List Int → Bool) (hd : rows.Nodup) (hl : ∀ row∈rows,row.Nodup)
    (ht : ∀ row∈rows,cnfSignedTautology row=false) :
    cnfCommonLoopInvariant (cnfCommonKeptTernaries rows excluded) cnfCommonRowKeys
      (cnfCommonInitialState rows excluded) (cnfCommonInitialActive rows excluded)
      (cnfCommonInitialKeys rows excluded) := by
  refine ⟨?_,current_cnf_common_kept_initial_remaining rows excluded,
    current_cnf_common_initial_count_keys_nodup _,current_cnf_common_initial_support _,?_,?_⟩
  · apply current_cnf_initial_deletion_invariant
    apply current_cnf_common_entries_nodup rows excluded hd
    intro row hr
    exact current_cnf_common_kept_row_keys_nodup row (hl row hr) (ht row hr)
  · intro row hr
    have hm := ((current_cnf_common_kept_ternary_member rows excluded row).mp hr).1
    exact current_cnf_common_kept_row_keys_nodup row (hl row hm) (ht row hm)
  · intro row hr
    exact current_cnf_common_row_keys_nonempty row
      ((current_cnf_common_kept_ternary_member rows excluded row).mp hr).2.1

theorem current_cnf_common_filtered_loop_invariant (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup) :
    cnfCommonLoopInvariant (cnfCommonKeptTernaries (cnfRemoveTautologies original) excluded)
      cnfCommonRowKeys (cnfCommonInitialState (cnfRemoveTautologies original) excluded)
      (cnfCommonInitialActive (cnfRemoveTautologies original) excluded)
      (cnfCommonInitialKeys (cnfRemoveTautologies original) excluded) := by
  apply current_cnf_common_kept_loop_invariant
  · exact hd.filter _
  · intro row hr
    exact hl row ((current_cnf_remove_tautologies_member original row).mp hr).1
  · intro row hr
    exact ((current_cnf_remove_tautologies_member original row).mp hr).2

theorem current_cnf_common_filtered_find_coverage (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (row : List Int) :
    row∈original ∧ cnfSignedTautology row=false ∧ row.length=3 ∧ excluded row=false ↔
      ∃ group∈cnfCommonFilteredFind original excluded,row∈group.2 := by
  have hi := current_cnf_common_filtered_loop_invariant original excluded hd hl
  have hc := current_cnf_common_loop_coverage _ cnfCommonRowKeys _ _ _ hi row
  simpa only [current_cnf_common_kept_ternary_member,current_cnf_remove_tautologies_member,
    and_assoc,cnfCommonFilteredFind,cnfCommonFind] using hc

end CryptoQUBO
