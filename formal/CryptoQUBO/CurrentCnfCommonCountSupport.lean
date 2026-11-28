module
public import CryptoQUBO.CurrentCnfCommonGroupRemaining
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfReverseEraseKey {K : Type} [DecidableEq K]
    (reverse : Nat → List K) (old : Nat) (key : K) : Nat → List K :=
  fun c => if c=old then (reverse c).erase key else reverse c

def cnfReverseEraseCountKeys {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K) : List Nat :=
  if (reverse old).erase key=[] then keys.erase old else keys

def cnfReverseAppendCountKey (keys : List Nat) (count : Nat) : List Nat :=
  if count∈keys then keys else keys++[count]

def cnfReverseMoveCountKeys {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K) : List Nat :=
  let removed := cnfReverseEraseCountKeys keys reverse old key
  if old-1≠0 then cnfReverseAppendCountKey removed (old-1) else removed

theorem current_cnf_reverse_erase_count_keys_nodup {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K) (hd : keys.Nodup) :
    (cnfReverseEraseCountKeys keys reverse old key).Nodup := by
  unfold cnfReverseEraseCountKeys
  split
  · exact hd.erase old
  · exact hd

theorem current_cnf_reverse_append_count_key_nodup (keys : List Nat) (count : Nat)
    (hd : keys.Nodup) : (cnfReverseAppendCountKey keys count).Nodup := by
  unfold cnfReverseAppendCountKey
  split
  · exact hd
  · rename_i hn; simpa only [List.concat_eq_append] using hd.concat hn

theorem current_cnf_reverse_append_count_key_member (keys : List Nat) (count c : Nat) :
    c∈cnfReverseAppendCountKey keys count ↔ c∈keys ∨ c=count := by
  by_cases h : count∈keys <;> simp [cnfReverseAppendCountKey,h] <;> aesop

theorem current_cnf_reverse_erase_count_keys_support {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K)
    (hd : keys.Nodup) (hs : cnfReverseSupport keys reverse) :
    cnfReverseSupport (cnfReverseEraseCountKeys keys reverse old key)
      (cnfReverseEraseKey reverse old key) := by
  intro c
  by_cases he : (reverse old).erase key=[]
  · simp only [cnfReverseEraseCountKeys,ite_eq_left he,hd.mem_erase_iff]
    by_cases hc : c=old
    · subst c; simp [cnfReverseEraseKey,he]
    · simpa [cnfReverseEraseKey,hc] using (and_iff_right hc).trans (hs c)
  · simp only [cnfReverseEraseCountKeys,ite_eq_right he]
    by_cases hc : c=old
    · subst c
      have hne : reverse old≠[] := by intro h; simp [h] at he
      simpa [cnfReverseEraseKey,he,hne] using hs old
    · simpa [cnfReverseEraseKey,hc] using hs c

theorem current_cnf_reverse_move_count_keys_nodup {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K) (hd : keys.Nodup) :
    (cnfReverseMoveCountKeys keys reverse old key).Nodup := by
  have he := current_cnf_reverse_erase_count_keys_nodup keys reverse old key hd
  unfold cnfReverseMoveCountKeys
  split
  · exact current_cnf_reverse_append_count_key_nodup _ _ he
  · exact he

theorem current_cnf_reverse_move_count_keys_support {K : Type} [DecidableEq K]
    (keys : List Nat) (reverse : Nat → List K) (old : Nat) (key : K)
    (hd : keys.Nodup) (hs : cnfReverseSupport keys reverse) :
    cnfReverseSupport (cnfReverseMoveCountKeys keys reverse old key)
      (cnfReverseEraseMove reverse old key) := by
  have he := current_cnf_reverse_erase_count_keys_support keys reverse old key hd hs
  intro c
  by_cases hp : old-1≠0
  · simp only [cnfReverseMoveCountKeys,ite_eq_left hp,current_cnf_reverse_append_count_key_member]
    rw [he c]
    by_cases hc : c=old-1
    · subst c; simp [cnfReverseEraseMove,hp]
    · simpa [cnfReverseEraseMove,hc,cnfReverseEraseKey] using iff_self
        ((cnfReverseEraseKey reverse old key c)≠[])
  · simpa [cnfReverseMoveCountKeys,cnfReverseEraseMove,hp,cnfReverseEraseKey] using he c

end CryptoQUBO
