module
public import CryptoQUBO.CurrentIlpPackedBlocks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_flat_uniform_position {α : Type} (n m : Nat)
    (f : Fin m → Fin n → α) (j : Fin m) (i : Fin n) :
    ((List.ofFn fun k => List.ofFn (f k)).flatten)[j.val*n+i.val]?=some (f j i) := by
  induction m with
  | zero => exact Fin.elim0 j
  | succ m ih =>
    rw [List.ofFn_succ,List.flatten_cons]
    cases j using Fin.cases with
    | zero =>
      simp only [Fin.val_zero,zero_mul,zero_add]
      rw [List.getElem?_append_left (l₁ := List.ofFn (f 0)) (by simp)]
      simp
    | succ j =>
      rw [List.getElem?_append_right (l₁ := List.ofFn (f 0))
        (by simp only [List.length_ofFn,Fin.val_succ,Nat.add_mul,Nat.one_mul]; omega)]
      simp only [List.length_ofFn,Fin.val_succ]
      have he : (j.val+1)*n+i.val-n=j.val*n+i.val := by simp only [Nat.add_mul,Nat.one_mul]; omega
      rw [he]
      exact ih (fun k => f k.succ) j

theorem current_ilp_packed_input_linear_position (n m : Nat) (i : Fin n) :
    (ilpPackedSlots n m)[i.val]?=some (.inputLinear i) := by
  simp only [ilpPackedSlots,List.append_assoc]
  rw [List.getElem?_append_left (l₁ := List.ofFn IlpPackedSlot.inputLinear) (by simp)]
  simp

theorem current_ilp_packed_cross_position (n m : Nat) (j : Fin m) (i : Fin n) :
    (ilpPackedSlots n m)[n*(n+1)/2+j.val*n+i.val]?=some (.cross j i) := by
  rw [current_ilp_packed_blocks,List.append_assoc]
  rw [List.getElem?_append_right (l₁ := ilpPackedInputBlock n m)
    (by rw [current_ilp_packed_input_block_length]; omega)]
  rw [current_ilp_packed_input_block_length]
  have he : n*(n+1)/2+j.val*n+i.val-n*(n+1)/2=j.val*n+i.val := by omega
  rw [he]
  simp only [ilpPackedAuxBlock,List.append_assoc]
  rw [List.getElem?_append_left
    (l₁ := (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten)
    (by
      simp only [List.length_flatten,List.map_ofFn,Function.comp_apply,List.length_ofFn,List.sum_ofFn,
        Finset.sum_const,Finset.card_fin,smul_eq_mul]
      have hj := j.isLt
      have hi := i.isLt
      nlinarith)]
  exact current_ilp_flat_uniform_position n m IlpPackedSlot.cross j i

theorem current_ilp_packed_aux_linear_position (n m : Nat) (i : Fin m) :
    (ilpPackedSlots n m)[n*(n+1)/2+m*n+i.val]?=some (.auxLinear i) := by
  rw [current_ilp_packed_blocks,List.append_assoc]
  rw [List.getElem?_append_right (l₁ := ilpPackedInputBlock n m)
    (by rw [current_ilp_packed_input_block_length]; omega)]
  rw [current_ilp_packed_input_block_length]
  have he : n*(n+1)/2+m*n+i.val-n*(n+1)/2=m*n+i.val := by omega
  rw [he]
  simp only [ilpPackedAuxBlock,List.append_assoc]
  rw [List.getElem?_append_right
    (l₁ := (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten)
    (by simp [List.length_flatten,List.map_ofFn,List.sum_ofFn])]
  simp only [List.length_flatten,List.map_ofFn,Function.comp_apply,List.length_ofFn,
    List.sum_ofFn,Finset.sum_const,Finset.card_fin,smul_eq_mul]
  have hh : m*n+i.val-m*n=i.val := by omega
  rw [hh]
  rw [List.getElem?_append_left (l₁ := List.ofFn IlpPackedSlot.auxLinear) (by simp)]
  simp

theorem current_ilp_packed_offset_position (n m : Nat) :
    (ilpPackedSlots n m)[(n+m)*(n+m+1)/2]?=some .offset := by
  have h := congrArg (fun xs : List (IlpPackedSlot n m) => xs[0]?)
    (current_ilp_packed_offset_tail n m)
  simpa using h

end CryptoQUBO
