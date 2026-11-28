module
public import CryptoQUBO.CurrentCnfCommonLoopCoverage
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonKeptTernaries (rows : List (List Int)) (excluded : List Int → Bool) : List (List Int) :=
  rows.filter (fun row => decide (row.length=3 ∧ excluded row=false))

def cnfCommonInitialState (rows : List (List Int)) (excluded : List Int → Bool) :=
  (cnfCommonClauseMap rows excluded,cnfCommonCounts rows excluded,cnfCommonReverseInit rows excluded)

def cnfCommonInitialActive (rows : List (List Int)) (excluded : List Int → Bool) :=
  fun key => key∈cnfBucketKeyOrder (cnfCommonEntries rows excluded)

def cnfCommonInitialKeys (rows : List (List Int)) (excluded : List Int → Bool) :=
  cnfCommonInitialCountKeys (cnfCommonEntries rows excluded)

theorem current_cnf_common_kept_ternary_member (rows : List (List Int))
    (excluded : List Int → Bool) (row : List Int) :
    row∈cnfCommonKeptTernaries rows excluded ↔ row∈rows ∧ row.length=3 ∧ excluded row=false := by
  simp [cnfCommonKeptTernaries,and_assoc]

theorem current_cnf_common_row_keys_empty (row : List Int) (hn : row.length≠3) :
    cnfCommonRowKeys row=[] := by
  apply List.eq_nil_iff_forall_not_mem.mpr
  intro key hk; exact hn (current_cnf_common_row_key_arity row key hk)

theorem current_cnf_common_row_keys_nonempty (row : List Int) (hl : row.length=3) :
    cnfCommonRowKeys row≠[] := by
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  simp [cnfCommonRowKeys]

theorem current_cnf_common_kept_entries (rows : List (List Int)) (excluded : List Int → Bool) :
    cnfCommonEntries (cnfCommonKeptTernaries rows excluded) (fun _ => false)=
      cnfCommonEntries rows excluded := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    by_cases he : excluded row=true
    · simp_all [cnfCommonKeptTernaries,cnfCommonEntries]
    · have he0 : excluded row=false := Bool.eq_false_iff.mpr he
      by_cases hl : row.length=3
      · simp_all [cnfCommonKeptTernaries,cnfCommonEntries]
      · have hk := current_cnf_common_row_keys_empty row hl
        simp_all [cnfCommonKeptTernaries,cnfCommonEntries]

theorem current_cnf_common_kept_initial_remaining (rows : List (List Int))
    (excluded : List Int → Bool) :
    cnfCommonRemaining (cnfCommonKeptTernaries rows excluded) cnfCommonRowKeys
      (cnfCommonInitialState rows excluded) (cnfCommonInitialActive rows excluded) := by
  constructor
  · intro row hr key hk
    obtain ⟨hm,_,he⟩ := (current_cnf_common_kept_ternary_member rows excluded row).mp hr
    have hb := (current_cnf_common_clause_map_member rows excluded key row).mpr ⟨hm,he,hk⟩
    exact ⟨(current_cnf_bucket_key_order_member _ key).mpr
      ⟨row,(current_cnf_bucket_member _ key row).mp hb⟩,hb⟩
  · intro key _ row hr
    obtain ⟨hm,he,hk⟩ := (current_cnf_common_clause_map_member rows excluded key row).mp hr
    exact ⟨(current_cnf_common_kept_ternary_member rows excluded row).mpr
      ⟨hm,current_cnf_common_row_key_arity row key hk,he⟩,hk⟩

end CryptoQUBO
