module
public import CryptoQUBO.CurrentCnfCommonDelete
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Historical selected keys may still have positive stored counts. Only active
-- keys belong to reverse buckets; this predicate does not erase that history.
def cnfReverseTracks {K : Type} (reverse : Nat → List K) (counts : K → Nat)
    (active : K → Prop) : Prop :=
  ∀ count key,key∈reverse count ↔ active key ∧ count=counts key

def cnfDeleteActive {K : Type} [DecidableEq K] (active : K → Prop)
    (counts : K → Nat) (key : K) : K → Prop :=
  fun q => active q ∧ (q≠key ∨ 1<counts key)

theorem current_cnf_delete_reverse_tracks {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (counts : K → Nat) (active : K → Prop) (key : K)
    (hv : cnfReverseTracks reverse counts active) (hd : (reverse (counts key)).Nodup)
    (ha : active key) :
    cnfReverseTracks (cnfReverseEraseMove reverse (counts key) key)
      (cnfDeleteCount counts key) (cnfDeleteActive active counts key) := by
  intro count q
  rw [current_cnf_reverse_erase_move_member reverse (counts key) count key q hd,hv count q]
  by_cases hq : q=key
  · subst q
    simp only [cnfDeleteCount,cnfDeleteActive,ite_true,ne_eq,not_true_eq_false,
      false_or,ha,true_and,or_false]
    omega
  · simp [cnfDeleteActive,cnfDeleteCount,hq]

theorem current_cnf_delete_reverse_nodup {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (counts : K → Nat) (active : K → Prop) (key : K)
    (hv : cnfReverseTracks reverse counts active) (hd : ∀ count,(reverse count).Nodup) :
    ∀ count,(cnfReverseEraseMove reverse (counts key) key count).Nodup := by
  apply current_cnf_reverse_erase_move_nodup reverse (counts key) key hd
  intro count hm
  exact ((hv count key).mp hm).2

theorem current_cnf_delete_source_preconditions {K V : Type} [DecidableEq K]
    (buckets : K → List V) (counts : K → Nat) (reverse : Nat → List K)
    (active : K → Prop) (key : K) (row : V)
    (hc : ∀ q,counts q=(buckets q).length) (hv : cnfReverseTracks reverse counts active)
    (ha : active key) (hr : row∈buckets key) :
    row∈buckets key ∧ key∈reverse (counts key) ∧ 0<counts key := by
  refine ⟨hr,(hv (counts key) key).mpr ⟨ha,rfl⟩,?_⟩
  rw [hc key]
  exact List.length_pos_of_mem hr

theorem current_cnf_delete_preserves_positive_active {K : Type}
    [DecidableEq K] (counts : K → Nat) (active : K → Prop) (key : K)
    (hp : ∀ q,active q → 0<counts q) :
    ∀ q,cnfDeleteActive active counts key q → 0<cnfDeleteCount counts key q := by
  intro q hq
  by_cases he : q=key
  · subst q
    have h := hq.2
    simp only [ne_eq,not_true_eq_false,false_or] at h
    simp [cnfDeleteCount]; omega
  · simpa [cnfDeleteCount,he] using hp q hq.1

theorem current_cnf_delete_invariant {K V : Type} [DecidableEq K] [DecidableEq V]
    (buckets : K → List V) (counts : K → Nat) (reverse : Nat → List K)
    (active : K → Prop) (key : K) (row : V)
    (hc : ∀ q,counts q=(buckets q).length)
    (hv : cnfReverseTracks reverse counts active)
    (hb : ∀ q,(buckets q).Nodup) (hd : ∀ count,(reverse count).Nodup)
    (hp : ∀ q,active q → 0<counts q) (ha : active key) (hr : row∈buckets key) :
    (∀ q,cnfDeleteCount counts key q=(cnfDeleteBucket buckets key row q).length) ∧
    cnfReverseTracks (cnfReverseEraseMove reverse (counts key) key)
      (cnfDeleteCount counts key) (cnfDeleteActive active counts key) ∧
    (∀ q,(cnfDeleteBucket buckets key row q).Nodup) ∧
    (∀ count,(cnfReverseEraseMove reverse (counts key) key count).Nodup) ∧
    (∀ q,cnfDeleteActive active counts key q → 0<cnfDeleteCount counts key q) ∧
    key∈reverse (counts key) := by
  exact ⟨current_cnf_delete_count_lengths buckets counts key row hc hr,
    current_cnf_delete_reverse_tracks reverse counts active key hv (hd _) ha,
    current_cnf_delete_bucket_nodup buckets key row hb,
    current_cnf_delete_reverse_nodup reverse counts active key hv hd,
    current_cnf_delete_preserves_positive_active counts active key hp,
    (hv (counts key) key).mpr ⟨ha,rfl⟩⟩

end CryptoQUBO
