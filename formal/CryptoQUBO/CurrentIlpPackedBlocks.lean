module
public import CryptoQUBO.CurrentIlpPackedExtract
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpPackedInputBlock (n m : Nat) : List (IlpPackedSlot n m) :=
  List.ofFn IlpPackedSlot.inputLinear ++
    (List.ofFn fun i : Fin n => (List.ofFn fun j : Fin n =>
      if i<j then [IlpPackedSlot.inputPair i j] else []).flatten).flatten

def ilpPackedAuxBlock (n m : Nat) : List (IlpPackedSlot n m) :=
  (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten ++
  List.ofFn IlpPackedSlot.auxLinear ++
  (List.ofFn fun i : Fin m => (List.ofFn fun j : Fin m =>
    if i<j then [IlpPackedSlot.auxPair i j] else []).flatten).flatten

theorem current_ilp_packed_blocks (n m : Nat) :
    ilpPackedSlots n m=ilpPackedInputBlock n m++ilpPackedAuxBlock n m++[.offset] := by
  simp [ilpPackedSlots,ilpPackedInputBlock,ilpPackedAuxBlock,List.append_assoc]

theorem current_ilp_packed_input_block_length (n m : Nat) :
    (ilpPackedInputBlock n m).length=n*(n+1)/2 := by
  have hc := current_ilp_packed_pair_count_twice n
  have hl : (ilpPackedInputBlock n m).length=n+ilpPackedPairCount n := by
    simp [ilpPackedInputBlock,ilpPackedPairCount,List.length_flatten,List.map_ofFn,List.sum_ofFn,apply_ite]
  rw [hl]
  have h : 2*(n+ilpPackedPairCount n)=n*(n+1) := by nlinarith
  omega

theorem current_ilp_packed_aux_block_length (n m : Nat) :
    (ilpPackedAuxBlock n m).length=(n+m)*(n+m+1)/2-n*(n+1)/2 := by
  have h := congrArg List.length (current_ilp_packed_blocks n m)
  simp only [List.length_append,List.length_singleton,current_ilp_packed_source_dimension,
    current_ilp_packed_input_block_length] at h
  omega

theorem current_ilp_packed_input_slice (n m : Nat) :
    (ilpPackedSlots n m).take (n*(n+1)/2)=ilpPackedInputBlock n m := by
  rw [current_ilp_packed_blocks,←current_ilp_packed_input_block_length n m]
  simp [List.append_assoc]

theorem current_ilp_packed_aux_slice (n m : Nat) :
    ((ilpPackedSlots n m).drop (n*(n+1)/2)).take
      ((n+m)*(n+m+1)/2-n*(n+1)/2)=ilpPackedAuxBlock n m := by
  rw [current_ilp_packed_blocks,←current_ilp_packed_aux_block_length n m,
    ←current_ilp_packed_input_block_length n m]
  simp [List.append_assoc]

theorem current_ilp_packed_offset_tail (n m : Nat) :
    (ilpPackedSlots n m).drop ((n+m)*(n+m+1)/2)=[.offset] := by
  have hl := current_ilp_packed_input_block_length n m
  have ha := current_ilp_packed_aux_block_length n m
  have hh := congrArg List.length (current_ilp_packed_blocks n m)
  simp only [List.length_append,List.length_singleton,current_ilp_packed_source_dimension] at hh
  have hd : (n+m)*(n+m+1)/2=
      (ilpPackedInputBlock n m).length+(ilpPackedAuxBlock n m).length := by omega
  rw [current_ilp_packed_blocks,hd,←List.length_append]
  simp

theorem current_ilp_packed_feature_aux_slice {n m : Nat} (u : Assignment n) (z : Assignment m) :
    ((((ilpPackedSlots n m).map (ilpPackedFeature u z)).drop (n*(n+1)/2)).take
      ((n+m)*(n+m+1)/2-n*(n+1)/2))=
      (ilpPackedAuxBlock n m).map (ilpPackedFeature u z) := by
  rw [←List.map_drop,←List.map_take,current_ilp_packed_aux_slice]

theorem current_ilp_packed_feature_input_slice {n m : Nat} (u : Assignment n) (z : Assignment m) :
    ((ilpPackedSlots n m).map (ilpPackedFeature u z)).take (n*(n+1)/2)=
      (ilpPackedInputBlock n m).map (ilpPackedFeature u z) := by
  rw [←List.map_take,current_ilp_packed_input_slice]

end CryptoQUBO
