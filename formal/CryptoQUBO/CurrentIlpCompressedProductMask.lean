module
public import CryptoQUBO.CurrentIlpActiveProductCursor
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpCompressedIntervalMask (start count tail : Nat) : List Int :=
  List.ofFn fun i : Fin (start+count+tail) =>
    if start≤i.val ∧ i.val<start+count then 1 else 0

theorem current_ilp_compressed_interval_mask (start count tail : Nat) :
    ilpCompressedIntervalMask start count tail=
      List.replicate start 0++List.replicate count 1++List.replicate tail 0 := by
  unfold ilpCompressedIntervalMask
  rw [List.ofFn_add,List.ofFn_add]
  congr 1
  · congr 1
    · rw [←List.ofFn_const start (0 : Int)]
      congr 1
      funext i
      have hi := i.isLt
      simp_all [show ¬(start≤i.val ∧ i.val<start+count) by omega]
    · rw [←List.ofFn_const count (1 : Int)]
      congr 1
      funext i
      have hi := i.isLt
      simp_all [show start≤start+i.val ∧ start+i.val<start+count by omega]
  · rw [←List.ofFn_const tail (0 : Int)]
    congr 1
    funext i
    simp only [Fin.val_natAdd]
    simp only [show ¬(start≤start+count+i.val ∧ start+count+i.val<start+count) by omega,↓reduceIte]

theorem current_ilp_dot_ones (xs : List Int) :
    ilpPackedDot xs (List.replicate xs.length 1)=xs.sum := by
  induction xs with
  | nil => rfl
  | cons a xs ih => simpa [ilpPackedDot,List.replicate_succ] using congrArg (fun v => a+v) ih

theorem current_ilp_compressed_mask_dot (pre row post : List Int) :
    ilpPackedDot (pre++row++post)
      (ilpCompressedIntervalMask pre.length row.length post.length)=row.sum := by
  rw [current_ilp_compressed_interval_mask]
  simp only [List.append_assoc]
  rw [current_ilp_dot_append_equal _ _ _ _ (by simp)]
  rw [current_ilp_dot_append_equal _ _ _ _ (by simp)]
  rw [current_ilp_packed_zero_row,current_ilp_packed_zero_row,current_ilp_dot_ones]
  simp

theorem current_ilp_flatten_row_split {α : Type} (rows : List (List α))
    (row : Fin rows.length) :
    rows.flatten=(rows.take row.val).flatten++rows[row.val]++
      (rows.drop (row.val+1)).flatten := by
  have he : rows=rows.take row.val++rows[row.val]::rows.drop (row.val+1) :=
    by rw [List.cons_getElem_drop_succ]; exact (List.take_append_drop row.val rows).symm
  have h := congrArg List.flatten he
  simpa only [List.flatten_append,List.flatten_cons,List.append_assoc] using h

theorem current_ilp_compressed_product_row_dot (n : Nat)
    (table : Fin (2^n) → Assignment n) (products : Fin (2^n) → Fin n → Int)
    (row : Fin (2^n)) :
    ilpPackedDot (ilpAllsubsProductRows n table products).flatten
      (ilpCompressedIntervalMask (ilpAllsubsProductCursor n table row.val)
        (∑ i : Fin n,natBit (table row i))
        (((ilpAllsubsProductRows n table products).drop (row.val+1)).flatten.length))=
      ∑ i : Fin n,if table row i then products row i else 0 := by
  let rows := ilpAllsubsProductRows n table products
  have hi : row.val<rows.length := by simp [rows,ilpAllsubsProductRows]
  have h := current_ilp_compressed_mask_dot (rows.take row.val).flatten
    (ilpActiveProducts (table row) (products row)) (rows.drop (row.val+1)).flatten
  rw [current_ilp_allsubs_product_prefix_length,current_ilp_active_length,
    current_ilp_active_sum] at h
  have split := current_ilp_flatten_row_split rows ⟨row.val,hi⟩
  have hr : rows[row.val]=ilpActiveProducts (table row) (products row) := by
    simp [rows,ilpAllsubsProductRows]
  rw [hr] at split
  change ilpPackedDot rows.flatten _=_
  rw [split]
  exact h

theorem current_ilp_one_aux_compressed_position {α : Type} (n : Nat)
    (pre post : List α) (table : Fin (2^n) → Assignment n)
    (products : Fin (2^n) → Fin n → α)
    (hlen : pre.length=(n+1)*(n+2)/2+1+2^n)
    (row : Fin (2^n)) (i : Fin n) (hi : table row i=true) :
    (pre++(ilpAllsubsProductRows n table products).flatten++post)[
      (n+1)*(n+2)/2+1+2^n+ilpAllsubsProductCursor n table row.val+
        ilpActiveCursor (table row) i.val]?=some (products row i) := by
  have h := current_ilp_append_lookup pre (ilpAllsubsProductRows n table products).flatten
    post _ _ (current_ilp_allsubs_product_position n table products row i hi)
  simpa only [hlen,Nat.add_assoc] using h

end CryptoQUBO
