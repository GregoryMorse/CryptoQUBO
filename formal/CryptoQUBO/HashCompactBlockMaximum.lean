module
public import CryptoQUBO.HashUniformBlockMaximum
public import CryptoQUBO.HashMixedRadixWordSum
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Dense little-endian block-bit packing; no high bits are padded. -/
def hashMixedBlockIndex : (n : Nat) → (w : Fin n → Nat) →
    (t : Fin n) → Fin (w t) → Fin (hashTotalWidth n w)
  | 0, _, t => Fin.elim0 t
  | n+1, w, t => Fin.cases
      (fun b => inputIndex (w 0) (hashTotalWidth n (fun i => w i.succ)) b)
      (fun t b => auxIndex (w 0) _ (hashMixedBlockIndex n (fun i => w i.succ) t b)) t

theorem hash_mixed_block_index_injective (n : Nat) (w : Fin n → Nat)
    (t : Fin n) (b : Fin (w t)) (s : Fin n) (d : Fin (w s))
    (h : hashMixedBlockIndex n w t b=hashMixedBlockIndex n w s d) :
    t=s ∧ b.val=d.val := by
  induction n with
  | zero => exact Fin.elim0 t
  | succ n ih =>
    revert b
    refine Fin.cases ?_ (fun t => ?_) t
    · intro b
      revert d
      refine Fin.cases ?_ (fun s => ?_) s
      · intro d h
        have hv:=congrArg Fin.val h
        change b.val=d.val at hv
        exact ⟨rfl,hv⟩
      · intro d h
        have hv:=congrArg Fin.val h
        change b.val=w 0+(hashMixedBlockIndex n (fun i => w i.succ) s d).val at hv
        have hb:=b.isLt; omega
    · intro b
      revert d
      refine Fin.cases ?_ (fun s => ?_) s
      · intro d h
        have hv:=congrArg Fin.val h
        change w 0+(hashMixedBlockIndex n (fun i => w i.succ) t b).val=d.val at hv
        have hd:=d.isLt; omega
      · intro d h
        have hv:=congrArg Fin.val h
        change w 0+(hashMixedBlockIndex n (fun i => w i.succ) t b).val=
          w 0+(hashMixedBlockIndex n (fun i => w i.succ) s d).val at hv
        have he : hashMixedBlockIndex n (fun i => w i.succ) t b=
            hashMixedBlockIndex n (fun i => w i.succ) s d := Fin.ext (by omega)
        obtain ⟨ht,hb⟩ := ih (fun i => w i.succ) t b s d he
        exact ⟨congrArg Fin.succ ht,hb⟩

theorem hash_mixed_block_index_surjective (n : Nat) (w : Fin n → Nat)
    (p : Fin (hashTotalWidth n w)) :
    ∃ t, ∃ b, hashMixedBlockIndex n w t b=p := by
  induction n with
  | zero => exact Fin.elim0 p
  | succ n ih =>
    change Fin (w 0+hashTotalWidth n (fun i => w i.succ)) at p
    refine Fin.addCases ?_ ?_ p
    · intro b; exact ⟨0,b,rfl⟩
    · intro q
      obtain ⟨t,b,h⟩ := ih (fun i => w i.succ) q
      exact ⟨t.succ,b,congrArg (auxIndex (w 0) _) h⟩

def hashMixedPrimaryWire (m n : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t : Fin n) (b : Fin (w t)) : Fin ((m+1)*hashTotalWidth n w) :=
  additionPairIndex tag (hashMixedBlockIndex n w t b)

def hashCompactBlockQubo (m n k : Nat) (w : Fin n → Nat) :
    Quadratic ((m+1)*hashTotalWidth n w+n*k) :=
  hashMixedAllocatedQubo m n k w
    (fun j t b => hashMixedPrimaryWire m n w (inputIndex m 1 j) t b)
    (fun t b => hashMixedPrimaryWire m n w (auxIndex m 1 0) t b)

theorem hash_compact_primary_word_value (m n : Nat) (w : Fin n → Nat)
    (tag r : Fin (m+1)) (t s : Fin n) (b : Fin (w t)) :
    binaryValue (w s) (fun d => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
      (hashMixedPrimaryWire m n w r s d))=if r=tag ∧ s=t then 2^b.val else 0 := by
  by_cases h : r=tag ∧ s=t
  · obtain ⟨rfl,rfl⟩ := h
    have he : (fun d : Fin (w s) => coefficientOneAssignment (hashMixedPrimaryWire m n w r s b)
        (hashMixedPrimaryWire m n w r s d))=coefficientOneAssignment b := by
      funext d
      have hh : hashMixedPrimaryWire m n w r s d=hashMixedPrimaryWire m n w r s b ↔ d=b := by
        constructor
        · intro h
          have hp := (addition_pair_index_injective _ _ _ _ h).2
          exact Fin.ext (hash_mixed_block_index_injective n w s d s b hp).2
        · intro h; subst d; rfl
      simp only [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_one]; simp
  · have he : (fun d : Fin (w s) => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
        (hashMixedPrimaryWire m n w r s d))=(fun _ => false) := by
      funext d
      have hh : hashMixedPrimaryWire m n w r s d≠hashMixedPrimaryWire m n w tag t b := by
        intro he
        obtain ⟨hr,hp⟩ := addition_pair_index_injective _ _ _ _ he
        exact h ⟨hr,(hash_mixed_block_index_injective n w s d t b hp).1⟩
      simp [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_false]; simp [h]

theorem hash_compact_primary_load (m n : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t s : Fin n) (b : Fin (w t)) :
    (hashAdditionColumnSum m (fun j => binaryValue (w s) (fun d =>
      coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
        (hashMixedPrimaryWire m n w (inputIndex m 1 j) s d))) : Int)-
    (binaryValue (w s) (fun d => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
      (hashMixedPrimaryWire m n w (auxIndex m 1 0) s d)) : Int)=
      if s=t then (if tag.val<m then ((2^b.val : Nat) : Int) else -((2^b.val : Nat) : Int)) else 0 := by
  simp only [hash_compact_primary_word_value]
  by_cases hs : s=t
  · simp only [hs,and_true,↓reduceIte]
    by_cases ht : tag.val<m
    · let j : Fin m := ⟨tag.val,ht⟩
      have he : tag=inputIndex m 1 j := rfl
      have hin : ∀ i : Fin m, inputIndex m 1 i=tag ↔ i=j := by
        intro i; rw [he]; simp [inputIndex,Fin.ext_iff]
      have hout : auxIndex m 1 0≠tag := by
        intro h; have hv:=congrArg Fin.val h; change m+0=tag.val at hv; omega
      simp only [hin,hout,↓reduceIte,hash_column_sum_single,Int.natCast_zero,Int.sub_zero,ht]
    · have hout : auxIndex m 1 0=tag := by
        apply Fin.ext; change m+0=tag.val; have hb:=tag.isLt; omega
      have hin : ∀ i : Fin m, inputIndex m 1 i≠tag := by
        intro i h; have hv:=congrArg Fin.val h; change i.val=tag.val at hv; have hi:=i.isLt; omega
      simp only [hin,hout,↓reduceIte,hash_column_sum_zero,Int.natCast_zero,Int.zero_sub,ht]
  · simp only [hs,and_false,↓reduceIte,hash_column_sum_zero,Int.natCast_zero,Int.sub_self]

/-- No primary coefficient is multiplied by the number of operands or blocks. -/
theorem hash_compact_primary_diagonal (m n k : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t : Fin n) (b : Fin (w t)) :
    (hashCompactBlockQubo m n k w).linear
      (inputIndex ((m+1)*hashTotalWidth n w) (n*k) (hashMixedPrimaryWire m n w tag t b))=
      ((2^(2*b.val) : Nat) : Int) := by
  rw [hashCompactBlockQubo,hash_allocated_primary_diagonal]
  simp only [hash_compact_primary_load]
  have he : (fun s : Fin n =>
      (if s=t then (if tag.val<m then ((2^b.val : Nat) : Int) else -((2^b.val : Nat) : Int)) else 0)^2)=
      (fun s : Fin n => if s=t then (((2^b.val : Nat) : Int)^2) else 0) := by
    funext s
    by_cases hs : s=t <;> by_cases ht : tag.val<m <;>
      simp [hs,ht,Int.pow_succ,Int.pow_zero,Int.one_mul,Int.neg_mul_neg]
  rw [he]
  change sumFn n (fun s => if s=t then (((2^b.val : Nat) : Int)^2) else 0)=_
  rw [sumFn_single,←Int.natCast_pow,←Nat.pow_mul]
  congr 2; omega


/-- All physical coordinates, including zero-width blocks, are covered. -/
theorem hash_compact_all_diagonal_bound (m n k B : Nat) (w : Fin n → Nat)
    (hw : ∀ t, w t≤B) :
    ∀ i, (hashCompactBlockQubo m n k w).linear i≤(hashUniformBlockBudget B k : Int) := by
  intro i
  refine Fin.addCases ?_ ?_ i
  · intro p
    obtain ⟨tag,z,rfl⟩ := addition_pair_index_surjective p
    obtain ⟨t,b,h⟩ := hash_mixed_block_index_surjective n w z
    rw [←h]
    change (hashCompactBlockQubo m n k w).linear
      (inputIndex _ _ (hashMixedPrimaryWire m n w tag t b))≤_
    rw [hash_compact_primary_diagonal]
    apply Int.ofNat_le.mpr
    have hp := power_two_monotone (2*b.val) (2*B+2*(k-1)) (by have hb:=b.isLt; have ht:=hw t; omega)
    exact Nat.le_trans hp (Nat.le_add_right _ _)
  · intro c
    obtain ⟨t,b,rfl⟩ := addition_pair_index_surjective c
    change (hashCompactBlockQubo m n k w).linear (auxIndex _ _ (additionPairIndex t b))≤_
    rw [hashCompactBlockQubo,hash_allocated_carry_diagonal_power]
    apply Int.ofNat_le.mpr
    have hb : b.val≤k-1 := by have hb:=b.isLt; omega
    have hp := power_two_monotone (2*w t+2*b.val) (2*B+2*(k-1)) (by have ht:=hw t; omega)
    have hq := power_two_monotone (2*b.val) (2*(k-1)) (by omega)
    by_cases h : t.val+1<n
    · simp only [h,↓reduceIte]
      exact Nat.add_le_add hp hq
    · simp only [h,↓reduceIte,Nat.add_zero]
      exact Nat.le_trans hp (Nat.le_add_right _ _)

theorem hash_compact_all_coefficient_bounds (m n k B : Nat) (w : Fin n → Nat)
    (hw : ∀ t, w t≤B) :
    (∀ i, ((hashCompactBlockQubo m n k w).linear i).natAbs≤hashUniformBlockBudget B k) ∧
    (∀ i j, i.val<j.val → ((hashCompactBlockQubo m n k w).pair i j).natAbs≤2*hashUniformBlockBudget B k) :=
  hash_allocated_coefficient_bound_from_diagonal m n k w _ _
    (hashUniformBlockBudget B k) (hash_compact_all_diagonal_bound m n k B w hw)

/-- A full-width internal block supplies the attaining high carry; the final
block can be strictly shorter and no padding is inserted. -/
theorem hash_compact_high_carry_attains (m n k B : Nat) (w : Fin n → Nat)
    (t : Fin n) (ht : w t=B) (hnext : t.val+1<n) (hk : 1≤k) :
    ∃ i, (hashCompactBlockQubo m n k w).linear i=(hashUniformBlockBudget B k : Int) := by
  let b : Fin k := ⟨k-1,by omega⟩
  refine ⟨auxIndex _ _ (additionPairIndex t b),?_⟩
  rw [hashCompactBlockQubo,hash_allocated_carry_diagonal_power]
  simp only [ht,hnext,↓reduceIte,b,hashUniformBlockBudget]

theorem hash_compact_sharp_symmetric_maximum (m n k B : Nat) (w : Fin n → Nat)
    (hw : ∀ t, w t≤B) (ht : ∃ t, w t=B ∧ t.val+1<n) (hk : 1≤k) :
    (∀ i, ((hashCompactBlockQubo m n k w).linear i).natAbs≤hashUniformBlockBudget B k) ∧
    (∀ i j, i.val<j.val → ((hashCompactBlockQubo m n k w).pair i j).natAbs≤2*hashUniformBlockBudget B k) ∧
    (∃ i, (hashCompactBlockQubo m n k w).linear i=(hashUniformBlockBudget B k : Int)) := by
  obtain ⟨t,ht,hnext⟩ := ht
  exact ⟨(hash_compact_all_coefficient_bounds m n k B w hw).1,
    (hash_compact_all_coefficient_bounds m n k B w hw).2,
    hash_compact_high_carry_attains m n k B w t ht hnext hk⟩

/-- The actual six-block partition of32 bits, with a two-bit final block. -/
def hash32SixBlockWidths (t : Fin 6) : Nat := if t.val<5 then 6 else 2

def hash32OneBlockWidths (_ : Fin 32) : Nat := 1

theorem hash_32_six_block_total_width : hashTotalWidth 6 hash32SixBlockWidths=32 := by decide

theorem hash_32_one_block_total_width : hashTotalWidth 32 hash32OneBlockWidths=32 := by decide

theorem hash_32_six_block_sharp_maximum (m k : Nat) (hk : 1≤k) :
    (∀ i, ((hashCompactBlockQubo m 6 k hash32SixBlockWidths).linear i).natAbs≤hashUniformBlockBudget 6 k) ∧
    (∀ i j, i.val<j.val → ((hashCompactBlockQubo m 6 k hash32SixBlockWidths).pair i j).natAbs≤2*hashUniformBlockBudget 6 k) ∧
    (∃ i, (hashCompactBlockQubo m 6 k hash32SixBlockWidths).linear i=(hashUniformBlockBudget 6 k : Int)) := by
  apply hash_compact_sharp_symmetric_maximum
  · intro t; unfold hash32SixBlockWidths; split <;> decide
  · exact ⟨0,rfl,by decide⟩
  · exact hk

theorem hash_32_one_bit_blocks_sharp_maximum (m k : Nat) (hk : 1≤k) :
    (∀ i, ((hashCompactBlockQubo m 32 k hash32OneBlockWidths).linear i).natAbs≤hashUniformBlockBudget 1 k) ∧
    (∀ i j, i.val<j.val → ((hashCompactBlockQubo m 32 k hash32OneBlockWidths).pair i j).natAbs≤2*hashUniformBlockBudget 1 k) ∧
    (∃ i, (hashCompactBlockQubo m 32 k hash32OneBlockWidths).linear i=(hashUniformBlockBudget 1 k : Int)) := by
  apply hash_compact_sharp_symmetric_maximum
  · intro t; exact Nat.le_refl _
  · exact ⟨0,rfl,by decide⟩
  · exact hk

end CryptoQUBO
