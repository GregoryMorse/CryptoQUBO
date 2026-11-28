module
public import CryptoQUBO.CurrentIlpPackedPairCursor
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_packed_input_pair_position (n m : Nat) (i j : Fin n) (hij : i<j) :
    (ilpPackedSlots n m)[n+ilpPackedPairCursor n i.val+(j.val-i.val-1)]?=
      some (.inputPair i j) := by
  have h := current_ilp_append_lookup
    (List.ofFn (IlpPackedSlot.inputLinear (n:=n) (m:=m)))
    ((ilpPackedPairRows n IlpPackedSlot.inputPair).flatten)
    ((List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten ++
      List.ofFn IlpPackedSlot.auxLinear ++
      (ilpPackedPairRows m IlpPackedSlot.auxPair).flatten ++ [.offset])
    (ilpPackedPairCursor n i.val+(j.val-i.val-1)) (.inputPair i j)
    (current_ilp_pair_position n IlpPackedSlot.inputPair i j hij)
  simpa [ilpPackedSlots,ilpPackedPairRows,List.append_assoc,Nat.add_assoc] using h

theorem current_ilp_packed_aux_pair_position (n m : Nat) (i j : Fin m) (hij : i<j) :
    (ilpPackedSlots n m)[n*(n+1)/2+m*n+m+ilpPackedPairCursor m i.val+(j.val-i.val-1)]?=
      some (.auxPair i j) := by
  let pre := ilpPackedInputBlock n m ++
    (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten ++
    List.ofFn IlpPackedSlot.auxLinear
  have hl : pre.length=n*(n+1)/2+m*n+m := by
    simp [pre,current_ilp_packed_input_block_length,List.length_flatten,List.map_ofFn,List.sum_ofFn,Nat.add_assoc]
  have hs : ilpPackedSlots n m=pre++(ilpPackedPairRows m IlpPackedSlot.auxPair).flatten++[.offset] := by
    simp [ilpPackedSlots,pre,ilpPackedInputBlock,ilpPackedPairRows,List.append_assoc]
  have h := current_ilp_append_lookup pre
    ((ilpPackedPairRows m IlpPackedSlot.auxPair).flatten) [.offset]
    (ilpPackedPairCursor m i.val+(j.val-i.val-1)) (.auxPair i j)
    (current_ilp_pair_position m IlpPackedSlot.auxPair i j hij)
  rw [hl] at h
  rw [hs]
  simpa [Nat.add_assoc] using h

theorem current_ilp_packed_pair_cursor_complete (n : Nat) :
    n+ilpPackedPairCursor n n=n*(n+1)/2 := by
  have h := current_ilp_packed_input_block_length n 0
  simp only [ilpPackedInputBlock,List.length_append,List.length_ofFn] at h
  have hp := current_ilp_pair_prefix_length n n
    (IlpPackedSlot.inputPair (m:=0))
  have hl : (ilpPackedPairRows n (IlpPackedSlot.inputPair (m:=0))).length=n := by
    simp [ilpPackedPairRows]
  rw [List.take_of_length_le (by omega)] at hp
  simpa only [ilpPackedPairRows,←hp] using h

theorem current_ilp_packed_aux_pair_cursor_complete (n m : Nat) :
    n*(n+1)/2+m*n+m+ilpPackedPairCursor m m=(n+m)*(n+m+1)/2 := by
  have hp := current_ilp_pair_prefix_length m m
    (IlpPackedSlot.auxPair (n:=n))
  rw [List.take_of_length_le (by simp [ilpPackedPairRows])] at hp
  have hc : (ilpPackedAuxBlock n m).length=m*n+m+ilpPackedPairCursor m m := by
    change (((List.ofFn fun j : Fin m => List.ofFn fun i : Fin n =>
      IlpPackedSlot.cross j i).flatten ++ List.ofFn IlpPackedSlot.auxLinear) ++
      (ilpPackedPairRows m IlpPackedSlot.auxPair).flatten).length=_
    rw [List.length_append,List.length_append,List.length_ofFn,hp]
    simp [List.length_flatten,List.map_ofFn,List.sum_ofFn]
  have h := congrArg List.length (current_ilp_packed_blocks n m)
  simp only [List.length_append,List.length_singleton,current_ilp_packed_source_dimension,
    current_ilp_packed_input_block_length,hc] at h
  omega

end CryptoQUBO
