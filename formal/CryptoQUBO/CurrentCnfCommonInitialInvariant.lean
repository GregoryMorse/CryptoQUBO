module
public import CryptoQUBO.CurrentCnfCommonDeleteExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_erase_dups_loop_nodup {K : Type} [DecidableEq K]
    (rows acc : List K) (hd : acc.Nodup) :
    (List.eraseDupsBy.loop (· == ·) rows acc).Nodup := by
  induction rows generalizing acc with
  | nil => simpa only [List.eraseDupsBy.loop,List.nodup_reverse] using hd
  | cons row rows ih =>
    unfold List.eraseDupsBy.loop
    split
    · exact ih acc hd
    · rename_i h
      have hn : row∉acc := by
        have hne : ∀ x∈acc,row≠x := by simpa using h
        intro hr; exact hne row hr rfl
      exact ih (row::acc) (List.nodup_cons.mpr ⟨hn,hd⟩)

theorem current_cnf_bucket_key_order_nodup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) : (cnfBucketKeyOrder entries).Nodup :=
  current_cnf_erase_dups_loop_nodup (entries.map Prod.fst) [] (by simp)

theorem current_cnf_bucket_nodup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (hd : entries.Nodup) (key : K) :
    (cnfBucketRun entries key).Nodup := by
  rw [current_cnf_bucket_lookup]
  apply List.Nodup.map_on _ (hd.filter _)
  intro a ha b hb he
  obtain ⟨_,hka⟩ := List.mem_filter.mp ha
  obtain ⟨_,hkb⟩ := List.mem_filter.mp hb
  apply Prod.ext
  · exact (of_decide_eq_true hka).symm.trans (of_decide_eq_true hkb)
  · exact he

theorem current_cnf_reverse_init_lookup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (count : Nat) :
    cnfReverseCountInit entries count=
      (cnfBucketKeyOrder entries).filter (fun key => decide (count=cnfCountRun entries key)) := by
  simp [cnfReverseCountInit,current_cnf_bucket_lookup,cnfReverseCountEntries,
    List.filter_map,List.map_map,Function.comp_def]

theorem current_cnf_reverse_init_nodup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (count : Nat) : (cnfReverseCountInit entries count).Nodup := by
  rw [current_cnf_reverse_init_lookup]
  exact (current_cnf_bucket_key_order_nodup entries).filter _

theorem current_cnf_initial_deletion_invariant {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (hd : entries.Nodup) :
    cnfCommonDeletionInvariant
      (cnfBucketRun entries,cnfCountRun entries,cnfReverseCountInit entries)
      (fun key => key∈cnfBucketKeyOrder entries) := by
  refine ⟨current_cnf_count_bucket_length entries,?_,current_cnf_bucket_nodup entries hd,
    current_cnf_reverse_init_nodup entries,?_⟩
  · intro count key
    change key∈cnfReverseCountInit entries count ↔
      key∈cnfBucketKeyOrder entries ∧ count=cnfCountRun entries key
    rw [current_cnf_reverse_count_member,current_cnf_count_bucket_length]
  · intro key hk
    obtain ⟨v,hv⟩ := (current_cnf_bucket_key_order_member entries key).mp hk
    change 0<cnfCountRun entries key
    rw [current_cnf_count_bucket_length]
    exact List.length_pos_of_mem ((current_cnf_bucket_member entries key v).mpr hv)

theorem current_cnf_common_entries_nodup (rows : List (List Int))
    (excluded : List Int → Bool) (hd : rows.Nodup)
    (hk : ∀ row∈rows,(cnfCommonRowKeys row).Nodup) :
    (cnfCommonEntries rows excluded).Nodup := by
  apply List.nodup_flatMap.mpr
  constructor
  · intro row hr
    by_cases he : excluded row=true
    · simp [he]
    · simp only [he,ite_false]
      exact (hk row hr).map (fun a b h => congrArg Prod.fst h)
  · apply hd.imp
    intro a b hab pair ha hb
    by_cases hea : excluded a=true
    · simpa [hea] using ha
    by_cases heb : excluded b=true
    · simpa [heb] using hb
    have hea0 : excluded a=false := Bool.eq_false_iff.mpr hea
    have heb0 : excluded b=false := Bool.eq_false_iff.mpr heb
    simp only [hea0,heb0,Bool.false_eq_true,ite_false,List.mem_map] at ha hb
    obtain ⟨ka,_,hka⟩ := ha
    obtain ⟨kb,_,hkb⟩ := hb
    exact hab ((congrArg Prod.snd hka).trans (congrArg Prod.snd hkb).symm)

theorem current_cnf_common_kept_row_keys_nodup (row : List Int)
    (hd : row.Nodup) (ht : cnfSignedTautology row=false) : (cnfCommonRowKeys row).Nodup := by
  cases row with
  | nil => simp [cnfCommonRowKeys]
  | cons a tail => cases tail with
    | nil => simp [cnfCommonRowKeys]
    | cons b tail => cases tail with
      | nil => simp [cnfCommonRowKeys]
      | cons c tail => cases tail with
        | nil => exact current_cnf_common_kept_keys_nodup a b c hd ht
        | cons d tail => simp [cnfCommonRowKeys]

theorem current_cnf_filtered_common_initial_invariant (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup) (excluded : List Int → Bool) :
    cnfCommonDeletionInvariant
      (cnfCommonClauseMap (cnfRemoveTautologies original) excluded,
       cnfCommonCounts (cnfRemoveTautologies original) excluded,
       cnfCommonReverseInit (cnfRemoveTautologies original) excluded)
      (fun key => key∈cnfBucketKeyOrder (cnfCommonEntries (cnfRemoveTautologies original) excluded)) := by
  apply current_cnf_initial_deletion_invariant
  apply current_cnf_common_entries_nodup
  · exact hd.filter _
  · intro row hr
    obtain ⟨hm,ht⟩ := (current_cnf_remove_tautologies_member original row).mp hr
    exact current_cnf_common_kept_row_keys_nodup row (hl row hm) ht

end CryptoQUBO
