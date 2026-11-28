module
public import CryptoQUBO.CurrentCnfPreludeSourceTotalZeroSet
public import CryptoQUBO.OlderPackedSourceRanks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpSourceInputRow {n m N : Nat} (q : Quadratic (n+m)) (inputs : Fin n → Fin N)
    (i : Fin n) : List (QTerm N) :=
  [.linear (q.linear (i.castAdd m)) (inputs i)] ++
    (List.ofFn fun j : Fin n => if i<j then [.product (q.pair (i.castAdd m) (j.castAdd m)) (inputs i) (inputs j)] else []).flatten

def ilpSourceCrossRow {n m N : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (j : Fin m) : List (QTerm N) :=
  List.ofFn (fun i => .product (q.pair (i.castAdd m) (j.natAdd n)) (inputs i) (aux j))

def ilpSourceAuxRow {n m N : Nat} (q : Quadratic (n+m)) (aux : Fin m → Fin N)
    (i : Fin m) : List (QTerm N) :=
  [.linear (q.linear (i.natAdd n)) (aux i)] ++
    (List.ofFn fun j : Fin m => if i<j then [.product (q.pair (i.natAdd n) (j.natAdd n)) (aux i) (aux j)] else []).flatten

def ilpSourceTerms {n m N : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) : List (QTerm N) :=
  [.constant q.constant] ++ (List.ofFn (ilpSourceInputRow q inputs)).flatten ++
    (List.ofFn (ilpSourceCrossRow q inputs aux)).flatten ++ (List.ofFn (ilpSourceAuxRow q aux)).flatten

theorem current_ilp_source_triangular_start (n : Nat) :
    n+n.choose 2=n*(n+1)/2 := by
  have h := older_synthesis_twice_slot_count n
  change 2*(n+n.choose 2)=n*(n+1) at h
  omega

theorem current_ilp_source_coefficient_length {n m : Nat} (q : Quadratic (n+m)) :
    (olderPackedCoefficientList q).length=(n+m)*(n+m+1)/2+1 := by
  rw [older_packed_coefficient_list_length]
  have h := older_synthesis_twice_slot_count (n+m)
  omega

theorem current_ilp_source_input_coefficient_index {n m : Nat} (i : Fin n) :
    olderPackedRawRank (.inl (.inl i) : OlderPackedRawSlot n m)=i.val :=
  older_packed_source_primary_linear_rank i

theorem current_ilp_source_pair_coefficient_index {n m : Nat} (p : OlderJointPair n) :
    olderPackedRawRank (.inl (.inr (.inl p)) : OlderPackedRawSlot n m)=
      n+(olderSourcePairRows n).idxOf p :=
  older_packed_source_primary_pair_rank p

theorem current_ilp_source_cross_coefficient_index {n m : Nat} (j : Fin m) (i : Fin n) :
    olderPackedRawRank (.inl (.inr (.inr (.inl (j,i)))) : OlderPackedRawSlot n m)=
      n*(n+1)/2+j.val*n+i.val := by
  rw [older_packed_source_mixed_rank,current_ilp_source_triangular_start]

theorem current_ilp_source_aux_coefficient_index {n m : Nat} (j : Fin m) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inl j)))) : OlderPackedRawSlot n m)=
      n*(n+1)/2+m*n+j.val := by
  rw [older_packed_source_auxiliary_linear_rank,current_ilp_source_triangular_start]

theorem current_ilp_source_aux_pair_coefficient_index {n m : Nat} (p : OlderJointPair m) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inr (.inl p))))) : OlderPackedRawSlot n m)=
      n*(n+1)/2+m*n+m+(olderSourcePairRows m).idxOf p := by
  rw [older_packed_source_auxiliary_pair_rank,current_ilp_source_triangular_start]

theorem current_ilp_source_offset_coefficient_index (n m : Nat) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inr (.inr ()))))) : OlderPackedRawSlot n m)=
      (n+m)*(n+m+1)/2 := by
  rw [older_packed_source_constant_rank]
  have h := older_synthesis_twice_slot_count (n+m)
  omega

end CryptoQUBO
