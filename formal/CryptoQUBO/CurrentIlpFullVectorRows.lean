module
public import CryptoQUBO.CurrentIlpSourceProductStorage
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpSourceCrossMask (n : Nat) (row : Fin (2^n)) : List Int :=
  let start := ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val
  let count := ∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i)
  ilpCompressedIntervalMask start count ((2^n)/2*n-(start+count))

def ilpSourceAuxMask (n : Nat) (row : Fin (2^n)) : List Int :=
  ilpCompressedIntervalMask row.val 1 (2^n-(row.val+1))

def ilpOneAuxFullVector {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int) : List Int :=
  ilpOneAuxVector input cross aux offset++List.ofFn (fun r => bit (table r))++
    (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
      List.ofFn auxProducts

def ilpOneAuxFullRow (n : Nat) (row : Fin (2^n)) (flipped : Bool) : List Int :=
  (ilpPackedSlots n 1).map (ilpPackedFeature (cnfNaryTruthDecode n row.val) (fun _ => flipped))++
    List.replicate (2^n) 0++
    (if flipped then (ilpSourceCrossMask n row).map Neg.neg else ilpSourceCrossMask n row)++
    (if flipped then (ilpSourceAuxMask n row).map Neg.neg else ilpSourceAuxMask n row)

theorem current_ilp_source_cross_mask_length (n : Nat) (row : Fin (2^n)) :
    (ilpSourceCrossMask n row).length=(2^n)/2*n := by
  have h := current_ilp_decoded_product_cursor_bound n row
  simp only [ilpSourceCrossMask,ilpCompressedIntervalMask,List.length_ofFn]
  omega

theorem current_ilp_source_cross_mask_dot (n : Nat)
    (products : Fin (2^n) → Fin n → Int) (row : Fin (2^n)) :
    ilpPackedDot (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten
      (ilpSourceCrossMask n row)=
      ∑ i : Fin n,if cnfNaryTruthDecode n row.val i then products row i else 0 := by
  have h := current_ilp_compressed_product_row_dot n
    (fun r => cnfNaryTruthDecode n r.val) products row
  have hd := current_ilp_decoded_product_mask_domain n row
  have ht : (((ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).drop
      (row.val+1)).flatten.length)=
      (((ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) (fun _ _ => ())).drop
      (row.val+1)).flatten.length) := by
    simp [ilpAllsubsProductRows,List.length_flatten,List.map_drop,List.map_ofFn,
      Function.comp_def,current_ilp_active_length]
  have he : (((ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) (fun _ _ => ())).drop
      (row.val+1)).flatten.length)=
      (2^n)/2*n-(ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
        ∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i)) := by omega
  dsimp only [ilpSourceCrossMask]
  rw [←he,←ht]
  exact h

theorem current_ilp_source_singleton_mask_dot (xs : List Int) (k : Fin xs.length) :
    ilpPackedDot xs (ilpCompressedIntervalMask k.val 1 (xs.length-(k.val+1)))=xs[k.val] := by
  have split : xs=xs.take k.val++[xs[k.val]]++xs.drop (k.val+1) := by
    simp only [List.append_assoc,List.singleton_append,List.cons_getElem_drop_succ]
    exact (List.take_append_drop k.val xs).symm
  have h := current_ilp_compressed_mask_dot (xs.take k.val) [xs[k.val]] (xs.drop (k.val+1))
  simp only [List.length_take,Nat.min_eq_left (Nat.le_of_lt k.isLt),List.length_singleton,
    List.length_drop,List.sum_singleton] at h
  conv_lhs => arg 1; rw [split]
  exact h

theorem current_ilp_source_aux_mask_dot (n : Nat) (auxProducts : Fin (2^n) → Int)
    (row : Fin (2^n)) :
    ilpPackedDot (List.ofFn auxProducts) (ilpSourceAuxMask n row)=auxProducts row := by
  simpa only [List.length_ofFn,List.getElem_ofFn,ilpSourceAuxMask] using
    current_ilp_source_singleton_mask_dot (List.ofFn auxProducts)
      ⟨row.val,by simp⟩

theorem current_ilp_one_aux_full_row_energy {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (hi : input.length=n*(n+1)/2) (row : Fin (2^n)) :
    ilpPackedDot (ilpOneAuxFullVector input cross aux offset table products auxProducts)
      (ilpOneAuxFullRow n row false)=
      ilpOneAuxLinearized input offset (cnfNaryTruthDecode n row.val) (products row) (auxProducts row) ∧
    ilpPackedDot (ilpOneAuxFullVector input cross aux offset table products auxProducts)
      (ilpOneAuxFullRow n row true)=
      ilpOneAuxFlipped input cross aux offset (cnfNaryTruthDecode n row.val) (products row) (auxProducts row) := by
  have hl : (ilpOneAuxVector input cross aux offset).length=
      ((ilpPackedSlots n 1).map (ilpPackedFeature (cnfNaryTruthDecode n row.val) (fun _ => false))).length := by
    simp only [current_ilp_one_aux_vector_length input cross aux offset hi,List.length_map,
      current_ilp_packed_source_dimension]
  have ht : (List.ofFn fun r => bit (table r)).length=(List.replicate (2^n) (0:Int)).length := by simp
  have hz : ilpPackedDot (List.ofFn fun r => bit (table r)) (List.replicate (2^n) 0)=0 := by
    simpa only [List.length_ofFn] using current_ilp_packed_zero_row (List.ofFn fun r => bit (table r))
  have hc : (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten.length=
      (ilpSourceCrossMask n row).length := by
    rw [current_ilp_decoded_product_capacity,current_ilp_source_cross_mask_length]
  have hs : (∑ i : Fin n,if cnfNaryTruthDecode n row.val i then cross i-products row i else 0)=
      (∑ i : Fin n,cross i*bit (cnfNaryTruthDecode n row.val i))-
      ∑ i : Fin n,if cnfNaryTruthDecode n row.val i then products row i else 0 := by
    rw [←Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    cases cnfNaryTruthDecode n row.val i <;> simp [bit]
  constructor <;>
    simp only [ilpOneAuxFullVector,ilpOneAuxFullRow,Bool.false_eq_true,↓reduceIte,List.append_assoc]
  · rw [current_ilp_dot_append_equal _ _ _ _ hl,
      current_ilp_dot_append_equal _ _ _ _ ht,
      current_ilp_dot_append_equal _ _ _ _ hc,
      current_ilp_source_cross_mask_dot,current_ilp_source_aux_mask_dot]
    rw [current_ilp_one_aux_packed_energy input cross aux offset hi]
    rw [hz]
    simp [ilpOneAuxLinearized,bit,add_assoc,add_comm,add_left_comm]
  · have hlt : (ilpOneAuxVector input cross aux offset).length=
        ((ilpPackedSlots n 1).map (ilpPackedFeature (cnfNaryTruthDecode n row.val) (fun _ => true))).length := by
      simpa only [List.length_map] using hl
    rw [current_ilp_dot_append_equal _ _ _ _ hlt,
      current_ilp_dot_append_equal _ _ _ _ ht,
      current_ilp_dot_append_equal _ _ _ _ (by simpa using hc),
      current_ilp_packed_neg,current_ilp_packed_neg,
      current_ilp_source_cross_mask_dot,current_ilp_source_aux_mask_dot]
    rw [current_ilp_one_aux_packed_energy input cross aux offset hi]
    rw [hz]
    simp only [ilpOneAuxFlipped,hs,bit,↓reduceIte,mul_one]
    ring

end CryptoQUBO
