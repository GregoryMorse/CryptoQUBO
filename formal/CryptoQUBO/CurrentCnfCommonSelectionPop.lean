module
public import CryptoQUBO.CurrentCnfCommonInitialInvariant
public import CryptoQUBO.CurrentCnfCommonSelection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonInitialCountKeys {K V : Type} [DecidableEq K]
    (entries : List (K × V)) : List Nat :=
  ((cnfBucketKeyOrder entries).map (cnfCountRun entries)).eraseDups

def cnfReversePickPop {K : Type} (reverse : Nat → List K) (count : Nat) : Nat → List K :=
  fun c => if c=count then (reverse c).dropLast else reverse c

def cnfCommonDeactivate {K : Type} (active : K → Prop) (key : K) : K → Prop :=
  fun q => active q ∧ q≠key

def cnfCommonPopCountKeys {K : Type} (countKeys : List Nat) (reverse : Nat → List K)
    (count : Nat) : List Nat :=
  if (reverse count).dropLast=[] then countKeys.erase count else countKeys

theorem current_cnf_common_initial_count_keys_nodup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) : (cnfCommonInitialCountKeys entries).Nodup :=
  current_cnf_erase_dups_loop_nodup _ [] (by simp)

theorem current_cnf_common_initial_support {K V : Type} [DecidableEq K]
    (entries : List (K × V)) :
    cnfReverseSupport (cnfCommonInitialCountKeys entries) (cnfReverseCountInit entries) := by
  intro count
  simp only [cnfCommonInitialCountKeys,List.mem_eraseDups,List.mem_map]
  constructor
  · rintro ⟨key,hk,hc⟩ hempty
    have hm := (current_cnf_reverse_count_member entries count key).mpr
      ⟨hk,hc.symm.trans (current_cnf_count_bucket_length entries key)⟩
    simpa [hempty] using hm
  · intro hne
    have hex : ∃ key,key∈cnfReverseCountInit entries count := by
      cases h : cnfReverseCountInit entries count with
      | nil => exact False.elim (hne h)
      | cons key tail => exact ⟨key,by simp [h]⟩
    obtain ⟨key,hkey⟩ := hex
    obtain ⟨hk,hc⟩ := (current_cnf_reverse_count_member entries count key).mp hkey
    exact ⟨key,hk,(current_cnf_count_bucket_length entries key).trans hc.symm⟩

theorem current_cnf_last_pop_erase {K : Type} [DecidableEq K] (rows : List K) (key : K)
    (hd : rows.Nodup) (hl : rows.getLast?=some key) : rows.dropLast=rows.erase key := by
  obtain ⟨front,rfl⟩ := List.getLast?_eq_some_iff.mp hl
  have hn : key∉front := by
    intro hm
    exact (List.nodup_append.mp hd).2.2 key hm key (by simp) rfl
  rw [List.erase_append_right _ hn]
  simp

theorem current_cnf_common_pop_tracks {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (counts : K → Nat) (active : K → Prop)
    (count : Nat) (key : K) (hv : cnfReverseTracks reverse counts active)
    (hd : (reverse count).Nodup) (hl : (reverse count).getLast?=some key) :
    cnfReverseTracks (cnfReversePickPop reverse count) counts (cnfCommonDeactivate active key) := by
  have hs := (hv count key).mp (List.mem_of_getLast? hl)
  intro c q
  by_cases hc : c=count
  · subst c
    rw [cnfReversePickPop,ite_eq_left rfl,current_cnf_last_pop_erase _ key hd hl,hd.mem_erase_iff,
      hv count q]
    simp [cnfCommonDeactivate,and_assoc,and_left_comm]
  · simp only [cnfReversePickPop,ite_eq_right hc,hv c q,cnfCommonDeactivate]
    constructor
    · rintro ⟨ha,he⟩
      refine ⟨⟨ha,?_⟩,he⟩
      intro hq; subst q; exact hc (he.trans hs.2.symm)
    · rintro ⟨⟨ha,_⟩,he⟩; exact ⟨ha,he⟩

theorem current_cnf_common_pop_support {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (count : Nat) (hd : countKeys.Nodup)
    (hs : cnfReverseSupport countKeys reverse) :
    cnfReverseSupport (cnfCommonPopCountKeys countKeys reverse count)
      (cnfReversePickPop reverse count) := by
  intro c
  by_cases he : (reverse count).dropLast=[]
  · simp only [cnfCommonPopCountKeys,ite_eq_left he,hd.mem_erase_iff]
    by_cases hc : c=count
    · subst c; simp [cnfReversePickPop,he]
    · simpa [cnfReversePickPop,hc] using (and_iff_right hc).trans (hs c)
  · simp only [cnfCommonPopCountKeys,ite_eq_right he]
    by_cases hc : c=count
    · subst c
      have hne : reverse count≠[] := by intro h; simp [h] at he
      simpa [cnfReversePickPop,he,hne] using hs count
    · simpa [cnfReversePickPop,hc] using hs c

theorem current_cnf_common_pop_invariant {K V : Type} [DecidableEq K]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (count : Nat) (key : K) (hi : cnfCommonDeletionInvariant state active)
    (hl : (state.2.2 count).getLast?=some key) :
    cnfCommonDeletionInvariant (state.1,state.2.1,cnfReversePickPop state.2.2 count)
      (cnfCommonDeactivate active key) := by
  obtain ⟨hc,hv,hb,hd,hp⟩ := hi
  refine ⟨hc,current_cnf_common_pop_tracks state.2.2 state.2.1 active count key hv (hd _) hl,hb,?_,?_⟩
  · intro c
    by_cases he : c=count
    · subst c
      simp only [cnfReversePickPop,if_pos rfl]
      rw [current_cnf_last_pop_erase _ key (hd _) hl]
      exact (hd count).erase key
    · simpa [cnfReversePickPop,he] using hd c
  · intro q hq; exact hp q hq.1

end CryptoQUBO
