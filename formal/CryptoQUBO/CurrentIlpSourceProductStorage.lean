module
public import CryptoQUBO.CurrentIlpTruthPopulation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem current_ilp_decoded_product_cursor_end (n : Nat) :
    ilpAllsubsProductCursor n (fun row => cnfNaryTruthDecode n row.val) (2^n)=
      (2^n)/2*n := by
  unfold ilpAllsubsProductCursor
  rw [List.take_of_length_le (by simp [ilpAllsubsProductRows])]
  exact current_ilp_decoded_product_capacity n (fun _ _ => ())

theorem current_ilp_decoded_product_mask_domain (n : Nat)
    (row : Fin (2^n)) :
    ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
      (∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i))+
      (((ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val)
        (fun _ _ => ())).drop (row.val+1)).flatten.length)=(2^n)/2*n := by
  let rows := ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) (fun _ _ => ())
  have hi : row.val<rows.length := by simp [rows,ilpAllsubsProductRows]
  have h := congrArg List.length (current_ilp_flatten_row_split rows ⟨row.val,hi⟩)
  simp only [List.length_append] at h
  have hr : rows[row.val]=ilpActiveProducts (cnfNaryTruthDecode n row.val) (fun _ => ()) := by
    simp [rows,ilpAllsubsProductRows]
  rw [hr,current_ilp_active_length,current_ilp_allsubs_product_prefix_length,
    current_ilp_decoded_product_capacity] at h
  exact h.symm

theorem current_ilp_decoded_product_cursor_bound (n : Nat)
    (row : Fin (2^n)) :
    ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
      (∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i))≤(2^n)/2*n := by
  have h := current_ilp_decoded_product_mask_domain n row
  omega

theorem current_ilp_decoded_active_product_bound (n : Nat)
    (row : Fin (2^n)) (i : Fin n) (hi : cnfNaryTruthDecode n row.val i=true) :
    ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
      ilpActiveCursor (cnfNaryTruthDecode n row.val) i.val<(2^n)/2*n := by
  have h := current_ilp_allsubs_product_position n
    (fun r => cnfNaryTruthDecode n r.val) (fun _ _ => ()) row i hi
  have hb := (List.getElem?_eq_some_iff.mp h).choose
  rwa [current_ilp_decoded_product_capacity] at hb

theorem current_ilp_one_aux_product_position {α : Type} (n : Nat)
    (pre post : List α) (products : Fin (2^n) → Fin n → α)
    (auxProducts : Fin (2^n) → α)
    (hlen : pre.length=(n+1)*(n+2)/2+1+2^n) (row : Fin (2^n)) :
    (pre++(ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
      List.ofFn auxProducts++post)[(n+1)*(n+2)/2+1+2^n+(2^n)/2*n+row.val]?=
        some (auxProducts row) := by
  have h := current_ilp_append_lookup
    (pre++(ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten)
    (List.ofFn auxProducts) post row.val (auxProducts row) (by simp)
  simpa only [List.length_append,hlen,current_ilp_decoded_product_capacity,List.append_assoc] using h

theorem current_ilp_one_aux_product_selector_dot (n : Nat)
    (pre post : List Int) (products : Fin (2^n) → Fin n → Int)
    (auxProducts : Fin (2^n) → Int) (row : Fin (2^n)) :
    ilpPackedDot
      (pre++(ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
        List.ofFn auxProducts++post)
      (ilpCompressedIntervalMask (pre.length+(2^n)/2*n+row.val) 1
        (2^n-(row.val+1)+post.length))=auxProducts row := by
  let xs := List.ofFn auxProducts
  have hi : row.val<xs.length := by simp [xs]
  have split : xs=xs.take row.val++[auxProducts row]++xs.drop (row.val+1) := by
    have he : xs=xs.take row.val++xs[row.val]::xs.drop (row.val+1) := by
      rw [List.cons_getElem_drop_succ]
      exact (List.take_append_drop row.val xs).symm
    simpa only [List.append_assoc,List.singleton_append,
      show xs[row.val]=auxProducts row by simp [xs]] using he
  have h := current_ilp_compressed_mask_dot
    (pre++(ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
      xs.take row.val) [auxProducts row] (xs.drop (row.val+1)++post)
  simp only [List.length_append,current_ilp_decoded_product_capacity,List.length_take,
    List.length_drop,List.length_singleton,List.sum_singleton] at h
  have hl : xs.length=2^n := by simp [xs]
  rw [hl,Nat.min_eq_left (Nat.le_of_lt row.isLt)] at h
  change ilpPackedDot (pre++_++xs++post) _=_
  rw [split]
  simpa only [List.append_assoc] using h

theorem current_ilp_one_aux_product_capacity_boundary (n : Nat) :
    (2^n)/2*n+2^n=(2^n)/2*(n+2)+(if n=0 then 1 else 0) := by
  cases n with
  | zero => decide
  | succ n =>
    have hd (k : Nat) : k*2/2=k := by omega
    simp only [pow_succ,hd,Nat.succ_ne_zero,↓reduceIte,Nat.add_zero]
    ring

end CryptoQUBO
