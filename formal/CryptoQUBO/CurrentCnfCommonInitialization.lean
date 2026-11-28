module
public import CryptoQUBO.CurrentCnfCommonBuckets
public import CryptoQUBO.CurrentCnfTautologyFilter
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonKey (a b : Nat) : Nat × Nat := (min a b,max a b)

def cnfCommonRowKeys (row : List Int) : List (Nat × Nat) :=
  match row with
  | [a,b,c] => [cnfCommonKey a.natAbs b.natAbs,cnfCommonKey b.natAbs c.natAbs,
      cnfCommonKey a.natAbs c.natAbs]
  | _ => []

-- Exclusion is parameterized. The actual caller's list-of-groups versus
-- frozenset-clause comparison is a separate runtime tag codec, not flattened.
def cnfCommonEntries (rows : List (List Int)) (excluded : List Int → Bool) :
    List ((Nat × Nat) × List Int) :=
  rows.flatMap (fun row => if excluded row then [] else
    (cnfCommonRowKeys row).map (fun key => (key,row)))

def cnfCommonClauseMap (rows : List (List Int)) (excluded : List Int → Bool) :
    (Nat × Nat) → List (List Int) := cnfBucketRun (cnfCommonEntries rows excluded)

def cnfCommonCounts (rows : List (List Int)) (excluded : List Int → Bool) :
    (Nat × Nat) → Nat := cnfCountRun (cnfCommonEntries rows excluded)

def cnfCommonReverseInit (rows : List (List Int)) (excluded : List Int → Bool) :
    Nat → List (Nat × Nat) := cnfReverseCountInit (cnfCommonEntries rows excluded)

theorem current_cnf_common_key_source (a b : Nat) :
    cnfCommonKey a b=if a>b then (b,a) else (a,b) := by
  by_cases h : a>b <;> simp [cnfCommonKey,h,min_def,max_def] <;> omega

theorem current_cnf_common_key_eq (a b c d : Nat) :
    cnfCommonKey a b=cnfCommonKey c d ↔ (a=c ∧ b=d) ∨ (a=d ∧ b=c) := by
  by_cases hab : a≤b <;> by_cases hcd : c≤d <;>
    simp [cnfCommonKey,min_def,max_def,hab,hcd,Prod.mk.injEq] <;> omega

theorem current_cnf_common_row_key_arity (row : List Int) (key : Nat × Nat)
    (hm : key∈cnfCommonRowKeys row) : row.length=3 := by
  cases row with
  | nil => simp [cnfCommonRowKeys] at hm
  | cons a tail => cases tail with
    | nil => simp [cnfCommonRowKeys] at hm
    | cons b tail => cases tail with
      | nil => simp [cnfCommonRowKeys] at hm
      | cons c tail => cases tail with
        | nil => rfl
        | cons d tail => simp [cnfCommonRowKeys] at hm

theorem current_cnf_common_entries_member (rows : List (List Int))
    (excluded : List Int → Bool) (key : Nat × Nat) (row : List Int) :
    (key,row)∈cnfCommonEntries rows excluded ↔
      row∈rows ∧ excluded row=false ∧ key∈cnfCommonRowKeys row := by
  simp only [cnfCommonEntries,List.mem_flatMap]
  constructor
  · rintro ⟨r,hr,hm⟩
    cases he : excluded r with
    | true => simp [he] at hm
    | false =>
      simp only [he,Bool.false_eq_true,if_false,List.mem_map,Prod.mk.injEq] at hm
      obtain ⟨k,hk,rfl,rfl⟩ := hm
      exact ⟨hr,he,hk⟩
  · rintro ⟨hr,he,hk⟩
    exact ⟨row,hr,by simp only [he,Bool.false_eq_true,if_false,List.mem_map]; exact ⟨key,hk,rfl⟩⟩

theorem current_cnf_common_clause_map_member (rows : List (List Int))
    (excluded : List Int → Bool) (key : Nat × Nat) (row : List Int) :
    row∈cnfCommonClauseMap rows excluded key ↔
      row∈rows ∧ excluded row=false ∧ key∈cnfCommonRowKeys row := by
  rw [cnfCommonClauseMap,current_cnf_bucket_member,current_cnf_common_entries_member]

theorem current_cnf_common_counts_exact (rows : List (List Int))
    (excluded : List Int → Bool) (key : Nat × Nat) :
    cnfCommonCounts rows excluded key=(cnfCommonClauseMap rows excluded key).length :=
  current_cnf_count_bucket_length (cnfCommonEntries rows excluded) key

theorem current_cnf_common_reverse_exact (rows : List (List Int))
    (excluded : List Int → Bool) (count : Nat) (key : Nat × Nat) :
    key∈cnfCommonReverseInit rows excluded count ↔
      key∈cnfBucketKeyOrder (cnfCommonEntries rows excluded) ∧
        count=(cnfCommonClauseMap rows excluded key).length :=
  current_cnf_reverse_count_member (cnfCommonEntries rows excluded) count key

theorem current_cnf_common_reverse_positive (rows : List (List Int))
    (excluded : List Int → Bool) (count : Nat) (key : Nat × Nat)
    (hm : key∈cnfCommonReverseInit rows excluded count) : 0<count :=
  current_cnf_reverse_count_positive (cnfCommonEntries rows excluded) count key hm

theorem current_cnf_common_bucket_subgroup (rows : List (List Int))
    (excluded : List Int → Bool) (key : Nat × Nat) (row : List Int)
    (hm : row∈cnfCommonClauseMap rows excluded key) : row∈rows ∧ row.length=3 := by
  obtain ⟨hr,_,hk⟩ := (current_cnf_common_clause_map_member rows excluded key row).mp hm
  exact ⟨hr,current_cnf_common_row_key_arity row key hk⟩

theorem current_cnf_common_kept_keys_nodup (a b c : Int)
    (hd : [a,b,c].Nodup) (ht : cnfSignedTautology [a,b,c]=false) :
    (cnfCommonRowKeys [a,b,c]).Nodup := by
  have h := current_cnf_kept_abs_nodup [a,b,c] ht hd
  simp only [List.map_cons,List.map_nil,List.nodup_cons,List.mem_cons,List.not_mem_nil,
    or_false,not_or,List.nodup_nil,and_true] at h
  simp only [cnfCommonRowKeys,List.nodup_cons,List.mem_cons,List.not_mem_nil,
    or_false,not_or,List.nodup_nil,and_true,current_cnf_common_key_eq]
  aesop

end CryptoQUBO
