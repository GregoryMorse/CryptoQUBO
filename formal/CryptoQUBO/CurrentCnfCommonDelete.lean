module
public import CryptoQUBO.CurrentCnfCommonBuckets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfDeleteBucket {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (key : K) (row : V) : K → List V :=
  fun q => if q=key then (buckets q).erase row else buckets q

def cnfDeleteCount {K : Type} [DecidableEq K] (counts : K → Nat) (key : K) : K → Nat :=
  fun q => if q=key then counts q-1 else counts q

-- Absence of a count in the source dictionary is represented by its empty
-- list. Source deletes an empty old bucket and creates the new bucket on append.
def cnfReverseEraseMove {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old : Nat) (key : K) : Nat → List K :=
  fun count =>
    let removed := if count=old then (reverse count).erase key else reverse count
    if old-1≠0 ∧ count=old-1 then removed++[key] else removed

theorem current_cnf_delete_bucket_lookup {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (key : K) (row : V) :
    cnfDeleteBucket buckets key row key=(buckets key).erase row := by simp [cnfDeleteBucket]

theorem current_cnf_delete_bucket_frame {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (key q : K) (row : V) (hq : q≠key) :
    cnfDeleteBucket buckets key row q=buckets q := by simp [cnfDeleteBucket,hq]

theorem current_cnf_delete_bucket_member {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (key q : K) (row value : V) (hd : (buckets key).Nodup) :
    value∈cnfDeleteBucket buckets key row q ↔
      value∈buckets q ∧ (q≠key ∨ value≠row) := by
  by_cases h : q=key
  · subst q; simp [cnfDeleteBucket,hd.mem_erase_iff,and_comm]
  · simp [cnfDeleteBucket,h]

theorem current_cnf_delete_bucket_nodup {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (key : K) (row : V) (hd : ∀ q,(buckets q).Nodup) :
    ∀ q,(cnfDeleteBucket buckets key row q).Nodup := by
  intro q; by_cases h : q=key
  · subst q; simpa [cnfDeleteBucket] using (hd key).erase row
  · simpa [cnfDeleteBucket,h] using hd q

theorem current_cnf_delete_count_lengths {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (counts : K → Nat) (key : K) (row : V)
    (hc : ∀ q,counts q=(buckets q).length) (hr : row∈buckets key) :
    ∀ q,cnfDeleteCount counts key q=(cnfDeleteBucket buckets key row q).length := by
  intro q; by_cases h : q=key
  · subst q; simp [cnfDeleteCount,cnfDeleteBucket,hc,List.length_erase_of_mem hr]
  · simp [cnfDeleteCount,cnfDeleteBucket,h,hc]

theorem current_cnf_reverse_erase_move_member {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old count : Nat) (key q : K)
    (hd : (reverse old).Nodup) :
    q∈cnfReverseEraseMove reverse old key count ↔
      (q∈reverse count ∧ (count≠old ∨ q≠key)) ∨
      (q=key ∧ 0<old-1 ∧ count=old-1) := by
  unfold cnfReverseEraseMove
  by_cases hc : count=old
  · rw [ite_eq_left hc]
    have ha : ¬(old-1≠0 ∧ count=old-1) := by omega
    rw [ite_eq_right ha,hc,hd.mem_erase_iff]
    constructor
    · rintro ⟨hn,hm⟩; exact Or.inl ⟨hm,Or.inr hn⟩
    · rintro (⟨hm,hn|hn⟩|⟨_,hp,he⟩)
      · contradiction
      · exact ⟨hn,hm⟩
      · omega
  · rw [ite_eq_right hc]
    by_cases ha : old-1≠0 ∧ count=old-1
    · rw [ite_eq_left ha,List.mem_append,List.mem_singleton]
      have hp : 0<old-1 := by omega
      constructor
      · rintro (hm|hq)
        · exact Or.inl ⟨hm,Or.inl hc⟩
        · exact Or.inr ⟨hq,hp,ha.2⟩
      · rintro (⟨hm,_⟩|⟨hq,_,_⟩)
        · exact Or.inl hm
        · exact Or.inr hq
    · rw [ite_eq_right ha]
      have hn : ¬(0<old-1 ∧ count=old-1) := by omega
      aesop

theorem current_cnf_reverse_erase_move_nodup {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old : Nat) (key : K)
    (hd : ∀ count,(reverse count).Nodup)
    (hu : ∀ count,key∈reverse count → count=old) :
    ∀ count,(cnfReverseEraseMove reverse old key count).Nodup := by
  intro count
  by_cases hc : count=old
  · subst count
    have ha : ¬(old-1≠0 ∧ old=old-1) := by omega
    simpa [cnfReverseEraseMove,ha] using (hd old).erase key
  · by_cases ha : old-1≠0 ∧ count=old-1
    · have hn : key∉reverse count := by intro h; exact hc (hu count h)
      simpa only [cnfReverseEraseMove,ite_eq_right hc,ite_eq_left ha,List.concat_eq_append] using List.Nodup.concat hn (hd count)
    · simpa [cnfReverseEraseMove,hc,ha] using hd count

theorem current_cnf_reverse_erase_move_old {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old : Nat) (key : K) :
    cnfReverseEraseMove reverse old key old=(reverse old).erase key := by
  have ha : ¬(old-1≠0 ∧ old=old-1) := by omega
  simp [cnfReverseEraseMove,ha]

theorem current_cnf_reverse_erase_move_new {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old : Nat) (key : K) (hp : 1<old) :
    cnfReverseEraseMove reverse old key (old-1)=reverse (old-1)++[key] := by
  have hn : old-1≠old := by omega
  have hp0 : old-1≠0 := by omega
  simp [cnfReverseEraseMove,hn,hp0]

end CryptoQUBO
