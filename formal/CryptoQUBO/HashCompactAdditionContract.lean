module
public import CryptoQUBO.HashCompactBlockMaximum
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Read one operand/output word from the actual dense primary allocation. -/
def hashCompactWord (m n : Nat) (w : Fin n → Nat)
    (x : Assignment ((m+1)*hashTotalWidth n w)) (tag : Fin (m+1)) :
    BitVec (hashTotalWidth n w) :=
  hashBlockWord n w (fun t b => x (hashMixedPrimaryWire m n w tag t b))

/-- The output tag denotes the sum of all operand tags, modulo the word width. -/
def hashCompactWordRelation (m n : Nat) (w : Fin n → Nat)
    (x : Assignment ((m+1)*hashTotalWidth n w)) : Prop :=
  hashWordSum (hashTotalWidth n w) m
    (fun j => hashCompactWord m n w x (inputIndex m 1 j)) =
      hashCompactWord m n w x (auxIndex m 1 0)

/-- One contract for the actual polynomial: common finite carry witnesses,
nonnegative objective, all merged coefficient bounds, and sharpness. The physical
primary and auxiliary dimensions occur in the domains, without padding. -/
def HashCompactAdditionContract (m n k : Nat) (w : Fin n → Nat) (D : Nat) : Prop :=
  Encodes (fun (x : Assignment ((m+1)*hashTotalWidth n w)) (s : Assignment (n*k)) =>
    (hashCompactBlockQubo m n k w).eval (joinAssignment x s))
    (hashCompactWordRelation m n w) ∧
  (∀ i, ((hashCompactBlockQubo m n k w).linear i).natAbs≤D) ∧
  (∀ i j, i.val<j.val → ((hashCompactBlockQubo m n k w).pair i j).natAbs≤2*D) ∧
  (∃ i, (hashCompactBlockQubo m n k w).linear i=(D : Int))

theorem hash_compact_word_sum_encodes (m n k : Nat) (w : Fin n → Nat)
    (hm : 0<m) (hk : m≤2^k) :
    Encodes (fun (x : Assignment ((m+1)*hashTotalWidth n w)) (s : Assignment (n*k)) =>
      (hashCompactBlockQubo m n k w).eval (joinAssignment x s))
      (hashCompactWordRelation m n w) :=
  hash_mixed_allocated_word_sum_encodes m n k hm hk w
    (fun j t b => hashMixedPrimaryWire m n w (inputIndex m 1 j) t b)
    (fun t b => hashMixedPrimaryWire m n w (auxIndex m 1 0) t b)

theorem hash_compact_addition_contract (m n k B : Nat) (w : Fin n → Nat)
    (hm : 0<m) (hcapacity : m≤2^k) (hw : ∀ t, w t≤B)
    (ht : ∃ t, w t=B ∧ t.val+1<n) (hk : 1≤k) :
    HashCompactAdditionContract m n k w (hashUniformBlockBudget B k) :=
  ⟨hash_compact_word_sum_encodes m n k w hm hcapacity,
    hash_compact_sharp_symmetric_maximum m n k B w hw ht hk⟩

theorem hash_compact_32_six_dimension (m k : Nat) :
    (m+1)*hashTotalWidth 6 hash32SixBlockWidths+6*k=(m+1)*32+6*k := by
  rw [hash_32_six_block_total_width]

theorem hash_compact_32_one_dimension (m k : Nat) :
    (m+1)*hashTotalWidth 32 hash32OneBlockWidths+32*k=(m+1)*32+32*k := by
  rw [hash_32_one_block_total_width]

/-- Four32-bit operands; six blocks,12 common carry auxiliaries,172 variables. -/
theorem hash_four_input_32_six_contract :
    HashCompactAdditionContract 4 6 2 hash32SixBlockWidths 16388 ∧
    (4+1)*hashTotalWidth 6 hash32SixBlockWidths+6*2=172 := by
  constructor
  · exact ⟨hash_compact_word_sum_encodes 4 6 2 _ (by decide) (by decide),
      hash_32_six_block_sharp_maximum 4 2 (by decide)⟩
  · rw [hash_compact_32_six_dimension]

/-- All five/six/seven-input SHA sums;18 carry auxiliaries. -/
theorem hash_sha_32_six_contract (m : Nat) (hm : 5≤m) (hm' : m≤7) :
    HashCompactAdditionContract m 6 3 hash32SixBlockWidths 65552 ∧
    (m+1)*hashTotalWidth 6 hash32SixBlockWidths+6*3=(m+1)*32+18 := by
  constructor
  · refine ⟨hash_compact_word_sum_encodes m 6 3 _ (by omega) (by omega), ?_⟩
    exact hash_32_six_block_sharp_maximum m 3 (by decide)
  · exact hash_compact_32_six_dimension m 3

/-- The same four-input addition with32 one-bit blocks and64 carry auxiliaries. -/
theorem hash_four_input_32_one_contract :
    HashCompactAdditionContract 4 32 2 hash32OneBlockWidths 20 ∧
    (4+1)*hashTotalWidth 32 hash32OneBlockWidths+32*2=224 := by
  constructor
  · exact ⟨hash_compact_word_sum_encodes 4 32 2 _ (by decide) (by decide),
      hash_32_one_bit_blocks_sharp_maximum 4 2 (by decide)⟩
  · rw [hash_compact_32_one_dimension]

/-- The SHA operand domain with one-bit blocks and96 carry auxiliaries. -/
theorem hash_sha_32_one_contract (m : Nat) (hm : 5≤m) (hm' : m≤7) :
    HashCompactAdditionContract m 32 3 hash32OneBlockWidths 80 ∧
    (m+1)*hashTotalWidth 32 hash32OneBlockWidths+32*3=(m+1)*32+96 := by
  constructor
  · refine ⟨hash_compact_word_sum_encodes m 32 3 _ (by omega) (by omega), ?_⟩
    exact hash_32_one_bit_blocks_sharp_maximum m 3 (by decide)
  · exact hash_compact_32_one_dimension m 3

end CryptoQUBO
