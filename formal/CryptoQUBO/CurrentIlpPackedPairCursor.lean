module
public import CryptoQUBO.CurrentIlpPackedPositions
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_cutoff_row {α : Type} (n lo : Nat) (f : Fin n → α) :
    (List.ofFn fun j : Fin n => if lo≤j.val then [f j] else []).flatten=
      (List.ofFn f).drop lo := by
  induction n generalizing lo with
  | zero => simp
  | succ n ih =>
    cases lo with
    | zero =>
      simpa [List.ofFn_succ] using ih 0 (fun j => f j.succ)
    | succ lo =>
      simpa [List.ofFn_succ] using ih lo (fun j => f j.succ)

theorem current_ilp_flat_row_position {α : Type} (rows : List (List α))
    (k p : Nat) (hk : k<rows.length) (hp : p<(rows[k]).length) :
    rows.flatten[((rows.take k).flatten).length+p]?=some ((rows[k])[p]) := by
  induction rows generalizing k with
  | nil => simp at hk
  | cons row rows ih =>
    cases k with
    | zero =>
      simp only [List.take_zero,List.flatten_nil,List.length_nil,zero_add,List.flatten_cons]
      rw [List.getElem?_append_left (l₁ := row) (by simpa using hp)]
      simp
    | succ k =>
      simp only [List.take_succ_cons,List.flatten_cons,List.length_append]
      rw [List.getElem?_append_right (l₁ := row) (by omega)]
      have he : row.length+(rows.take k).flatten.length+p-row.length=
          (rows.take k).flatten.length+p := by omega
      rw [he]
      exact ih k (by simpa using hk) hp

def ilpPackedPairRows {α : Type} (n : Nat) (f : Fin n → Fin n → α) : List (List α) :=
  List.ofFn fun i => (List.ofFn fun j => if i<j then [f i j] else []).flatten

def ilpPackedPairCursor (n k : Nat) : Nat :=
  (((ilpPackedPairRows n fun _ _ => ()).take k).flatten).length

theorem current_ilp_pair_row_range {α : Type} (n : Nat) (f : Fin n → Fin n → α)
    (i : Fin n) :
    (ilpPackedPairRows n f)[i.val]' (by simp [ilpPackedPairRows])= (List.ofFn (f i)).drop (i.val+1) := by
  simp only [ilpPackedPairRows,List.getElem_ofFn]
  convert current_ilp_cutoff_row n (i.val+1) (f i) using 1
  simp only [Fin.lt_def,Nat.add_one_le_iff]


theorem current_ilp_pair_rows_lengths {α : Type} (n : Nat) (f : Fin n → Fin n → α) :
    (ilpPackedPairRows n f).map List.length=List.ofFn (fun i : Fin n => n-(i.val+1)) := by
  apply List.ext_getElem
  · simp [ilpPackedPairRows]
  · intro k hk hk'
    simp only [List.getElem_map,List.getElem_ofFn]
    rw [current_ilp_pair_row_range n f ⟨k,by simpa [ilpPackedPairRows] using hk⟩]
    simp

theorem current_ilp_pair_prefix_length {α : Type} (n k : Nat) (f : Fin n → Fin n → α) :
    ((ilpPackedPairRows n f).take k).flatten.length=ilpPackedPairCursor n k := by
  unfold ilpPackedPairCursor
  simp only [List.length_flatten,List.map_take]
  rw [current_ilp_pair_rows_lengths,current_ilp_pair_rows_lengths]

theorem current_ilp_pair_position {α : Type} (n : Nat) (f : Fin n → Fin n → α)
    (i j : Fin n) (hij : i<j) :
    (ilpPackedPairRows n f).flatten[ilpPackedPairCursor n i.val+(j.val-i.val-1)]?=
      some (f i j) := by
  have hk : i.val<(ilpPackedPairRows n f).length := by simp [ilpPackedPairRows]
  have hp : j.val-i.val-1<((ilpPackedPairRows n f)[i.val]).length := by
    rw [current_ilp_pair_row_range n f i]
    simp only [List.length_drop,List.length_ofFn]
    have hi := i.isLt
    have hj := j.isLt
    have hh : i.val<j.val := hij
    omega
  have h := current_ilp_flat_row_position (ilpPackedPairRows n f) i.val (j.val-i.val-1) hk hp
  rw [current_ilp_pair_prefix_length] at h
  rw [←List.getElem?_eq_getElem hp] at h
  rw [current_ilp_pair_row_range n f i,List.getElem?_drop] at h
  have he : i.val+1+(j.val-i.val-1)=j.val := by have hh : i.val<j.val := hij; omega
  simpa [he] using h

theorem current_ilp_pair_cursor_zero (n : Nat) : ilpPackedPairCursor n 0=0 := by
  simp [ilpPackedPairCursor]

theorem current_ilp_pair_cursor_step (n : Nat) (i : Fin n) :
    ilpPackedPairCursor n (i.val+1)=ilpPackedPairCursor n i.val+(n-i.val-1) := by
  unfold ilpPackedPairCursor
  rw [List.take_succ_eq_append_getElem (by simp [ilpPackedPairRows]),List.flatten_append]
  simp only [List.length_append,List.flatten_singleton]
  rw [current_ilp_pair_row_range n (fun _ _ => ()) i]
  simp only [List.length_drop,List.length_ofFn]
  omega

theorem current_ilp_append_lookup {α : Type} (pre xs post : List α) (k : Nat) (a : α)
    (h : xs[k]?=some a) : (pre++xs++post)[pre.length+k]?=some a := by
  rw [List.append_assoc,List.getElem?_append_right (by omega)]
  have he : pre.length+k-pre.length=k := by omega
  rw [he,List.getElem?_append_left (List.getElem?_eq_some_iff.mp h).choose]
  exact h

end CryptoQUBO
