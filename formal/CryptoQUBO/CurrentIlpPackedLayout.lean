module
public import CryptoQUBO.CurrentIlpPackedRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpPackedPairCount (n : Nat) : Nat :=
  ∑ i : Fin n, ∑ j : Fin n, if i<j then 1 else 0

theorem current_ilp_packed_pair_count_succ (n : Nat) :
    ilpPackedPairCount (n+1)=n+ilpPackedPairCount n := by
  unfold ilpPackedPairCount
  simp only [Fin.sum_univ_succ,Fin.lt_def,Fin.val_zero,Fin.val_succ]
  simp only [Nat.zero_lt_succ,Nat.not_lt_zero,Nat.add_lt_add_iff_right,
    ↓reduceIte,zero_add,Finset.sum_const,
    Finset.card_fin,smul_eq_mul,mul_one]

theorem current_ilp_packed_pair_count_twice (n : Nat) :
    2*ilpPackedPairCount n+n=n*n := by
  induction n with
  | zero => simp [ilpPackedPairCount]
  | succ n ih =>
    rw [current_ilp_packed_pair_count_succ]
    nlinarith

theorem current_ilp_packed_slots_length (n m : Nat) :
    (ilpPackedSlots n m).length=
      n+ilpPackedPairCount n+m*n+m+ilpPackedPairCount m+1 := by
  simp [ilpPackedSlots,ilpPackedPairCount,List.length_flatten,List.map_ofFn,
    List.sum_ofFn,apply_ite,Nat.add_assoc]

theorem current_ilp_packed_source_dimension (n m : Nat) :
    (ilpPackedSlots n m).length=(n+m)*(n+m+1)/2+1 := by
  rw [current_ilp_packed_slots_length]
  have hn := current_ilp_packed_pair_count_twice n
  have hm := current_ilp_packed_pair_count_twice m
  have h : 2*(n+ilpPackedPairCount n+m*n+m+ilpPackedPairCount m)=
      (n+m)*(n+m+1) := by nlinarith
  omega

-- Next: all packed absolute indices (including i<j guards) and dn:d slicing;
-- actual Quadratic extraction from a length-d+1 source vector, no supplied-q
-- correspondence premise. Returned rounded-vector feasibility remains separate.
end CryptoQUBO
