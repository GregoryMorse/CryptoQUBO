module
public import CryptoQUBO.CurrentIlpOneAuxSourceRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpActiveProducts {α : Type} {n : Nat} (u : Assignment n) (f : Fin n → α) : List α :=
  (List.ofFn fun i => if u i then [f i] else []).flatten

def ilpActiveCursor {n : Nat} (u : Assignment n) (k : Nat) : Nat :=
  ((List.ofFn fun i => if u i then [()] else []).take k).flatten.length

theorem current_ilp_active_prefix_length {α : Type} {n : Nat}
    (u : Assignment n) (f : Fin n → α) (k : Nat) :
    ((List.ofFn fun i => if u i then [f i] else []).take k).flatten.length=
      ilpActiveCursor u k := by
  simp [ilpActiveCursor,List.length_flatten,List.map_take,List.map_ofFn,
    Function.comp_def,apply_ite]

theorem current_ilp_active_length {α : Type} {n : Nat}
    (u : Assignment n) (f : Fin n → α) :
    (ilpActiveProducts u f).length=∑ i : Fin n,natBit (u i) := by
  simp only [ilpActiveProducts,List.length_flatten,List.map_ofFn,List.sum_ofFn,
    Function.comp_def,apply_ite,List.length_singleton,List.length_nil]
  apply Finset.sum_congr rfl
  intro i _
  cases u i <;> rfl

theorem current_ilp_active_position {α : Type} {n : Nat} (u : Assignment n)
    (f : Fin n → α) (i : Fin n) (hi : u i=true) :
    (ilpActiveProducts u f)[ilpActiveCursor u i.val]?=some (f i) := by
  have h := current_ilp_flat_row_position
    (List.ofFn fun k => if u k then [f k] else []) i.val 0
    (by simp) (by simp [hi])
  rw [current_ilp_active_prefix_length] at h
  simpa [ilpActiveProducts,hi] using h

theorem current_ilp_active_cursor_zero {n : Nat} (u : Assignment n) :
    ilpActiveCursor u 0=0 := by simp [ilpActiveCursor]

theorem current_ilp_active_cursor_step {n : Nat} (u : Assignment n) (i : Fin n) :
    ilpActiveCursor u (i.val+1)=ilpActiveCursor u i.val+natBit (u i) := by
  unfold ilpActiveCursor
  rw [List.take_succ_eq_append_getElem (by simp),List.flatten_append]
  simp only [List.length_append,List.flatten_singleton,List.getElem_ofFn]
  cases u i <;> rfl

theorem current_ilp_active_cursor_end {n : Nat} (u : Assignment n) :
    ilpActiveCursor u n=∑ i : Fin n,natBit (u i) := by
  unfold ilpActiveCursor
  rw [show (List.ofFn fun i : Fin n => if u i then [()] else []).take n=
    (List.ofFn fun i : Fin n => if u i then [()] else []) from
      List.take_of_length_le (by simp)]
  exact current_ilp_active_length u (fun _ => ())

theorem current_ilp_active_sum {n : Nat} (u : Assignment n) (f : Fin n → Int) :
    (ilpActiveProducts u f).sum=∑ i : Fin n,if u i then f i else 0 := by
  simp [ilpActiveProducts,List.sum_flatten,List.map_ofFn,List.sum_ofFn,
    Function.comp_def,apply_ite]

def ilpAllsubsProductRows {α : Type} (n : Nat)
    (table : Fin (2^n) → Assignment n) (f : Fin (2^n) → Fin n → α) : List (List α) :=
  List.ofFn fun row => ilpActiveProducts (table row) (f row)

def ilpAllsubsProductCursor (n : Nat) (table : Fin (2^n) → Assignment n) (k : Nat) : Nat :=
  ((ilpAllsubsProductRows n table (fun _ _ => ())).take k).flatten.length

theorem current_ilp_allsubs_product_prefix_length {α : Type} (n : Nat)
    (table : Fin (2^n) → Assignment n) (f : Fin (2^n) → Fin n → α) (k : Nat) :
    ((ilpAllsubsProductRows n table f).take k).flatten.length=
      ilpAllsubsProductCursor n table k := by
  simp [ilpAllsubsProductCursor,ilpAllsubsProductRows,List.length_flatten,
    List.map_take,List.map_ofFn,Function.comp_def,current_ilp_active_length]

theorem current_ilp_allsubs_product_position {α : Type} (n : Nat)
    (table : Fin (2^n) → Assignment n) (f : Fin (2^n) → Fin n → α)
    (row : Fin (2^n)) (i : Fin n) (hi : table row i=true) :
    (ilpAllsubsProductRows n table f).flatten[ilpAllsubsProductCursor n table row.val+ilpActiveCursor (table row) i.val]?=
        some (f row i) := by
  have hp := current_ilp_active_position (table row) (f row) i hi
  have hbound := (List.getElem?_eq_some_iff.mp hp).choose
  have h := current_ilp_flat_row_position (ilpAllsubsProductRows n table f) row.val
    (ilpActiveCursor (table row) i.val) (by simp [ilpAllsubsProductRows])
    (by simpa [ilpAllsubsProductRows] using hbound)
  rw [current_ilp_allsubs_product_prefix_length] at h
  simpa only [ilpAllsubsProductRows,List.getElem_ofFn,
    ←List.getElem?_eq_getElem hbound,hp] using h

theorem current_ilp_allsubs_product_cursor_zero (n : Nat)
    (table : Fin (2^n) → Assignment n) : ilpAllsubsProductCursor n table 0=0 := by
  simp [ilpAllsubsProductCursor]

theorem current_ilp_allsubs_product_cursor_step (n : Nat)
    (table : Fin (2^n) → Assignment n) (row : Fin (2^n)) :
    ilpAllsubsProductCursor n table (row.val+1)=
      ilpAllsubsProductCursor n table row.val+∑ i : Fin n,natBit (table row i) := by
  unfold ilpAllsubsProductCursor
  rw [List.take_succ_eq_append_getElem (by simp [ilpAllsubsProductRows]),List.flatten_append]
  simp only [List.length_append,List.flatten_singleton,ilpAllsubsProductRows,
    List.getElem_ofFn,current_ilp_active_length]

end CryptoQUBO
