module
public import CryptoQUBO.HashPrimaryCoefficientLayout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Distinct operand/output, stage and bit coordinates of the block algorithm. -/
def hashBlockPrimaryWire (m n B : Nat) (tag : Fin (m+1)) (t : Fin n) (b : Fin B) :
    Fin ((m+1)*n*B) := additionPairIndex (additionPairIndex tag t) b

/-- The actual allocated generator on the uniform, distinct-primary layout. -/
def hashUniformBlockQubo (m n k B : Nat) : Quadratic ((m+1)*n*B+n*k) :=
  hashMixedAllocatedQubo m n k (fun _ => B)
    (fun j t b => hashBlockPrimaryWire m n B (inputIndex m 1 j) t b)
    (fun t b => hashBlockPrimaryWire m n B (auxIndex m 1 0) t b)

/-- The outgoing high carry square plus its next-row incoming square. -/
def hashUniformBlockBudget (B k : Nat) : Nat :=
  2^(2*B+2*(k-1))+2^(2*(k-1))

theorem hash_column_sum_single (m : Nat) (j : Fin m) (v : Nat) :
    hashAdditionColumnSum m (fun i => if i=j then v else 0)=v := by
  induction m with
  | zero => exact Fin.elim0 j
  | succ m ih =>
    refine Fin.cases ?_ (fun j => ?_) j
    · have ht : (fun i : Fin m => if i.succ=(0 : Fin (m+1)) then v else 0)=(fun _ => 0) := by
        funext i; simp [Fin.ext_iff]
      change (if (0 : Fin (m+1))=0 then v else 0)+hashAdditionColumnSum m (fun i => if i.succ=0 then v else 0)=v
      rw [ht,hash_column_sum_zero]; simp
    · have ht : (fun i : Fin m => if i.succ=j.succ then v else 0)=(fun i => if i=j then v else 0) := by
        funext i; simp
      have h0 : (0 : Fin (m+1))≠j.succ := by simp [Fin.ext_iff]
      change (if (0 : Fin (m+1))=j.succ then v else 0)+hashAdditionColumnSum m (fun i => if i.succ=j.succ then v else 0)=v
      rw [ht,ih]; simp [h0]

theorem hash_uniform_primary_word_value (m n B : Nat) (tag r : Fin (m+1))
    (t s : Fin n) (b : Fin B) :
    binaryValue B (fun d => coefficientOneAssignment (hashBlockPrimaryWire m n B tag t b)
      (hashBlockPrimaryWire m n B r s d))=
      if r=tag ∧ s=t then 2^b.val else 0 := by
  have h := hash_allocated_one_carry_values ((m+1)*n) B (additionPairIndex tag t) b (additionPairIndex r s)
  have he : additionPairIndex r s=additionPairIndex tag t ↔ r=tag ∧ s=t := by
    constructor
    · intro h; exact addition_pair_index_injective _ _ _ _ h
    · rintro ⟨rfl,rfl⟩; rfl
  simpa only [hashBlockPrimaryWire,he] using h

/-- Exact signed load of the unique owning operand or output coordinate. -/
theorem hash_uniform_primary_load (m n B : Nat) (tag : Fin (m+1))
    (t s : Fin n) (b : Fin B) :
    (hashAdditionColumnSum m (fun j => binaryValue B (fun d =>
      coefficientOneAssignment (hashBlockPrimaryWire m n B tag t b)
        (hashBlockPrimaryWire m n B (inputIndex m 1 j) s d))) : Int)-
    (binaryValue B (fun d => coefficientOneAssignment (hashBlockPrimaryWire m n B tag t b)
      (hashBlockPrimaryWire m n B (auxIndex m 1 0) s d)) : Int)=
      if s=t then (if tag.val<m then ((2^b.val : Nat) : Int) else -((2^b.val : Nat) : Int)) else 0 := by
  simp only [hash_uniform_primary_word_value]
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
theorem hash_uniform_primary_diagonal (m n k B : Nat) (tag : Fin (m+1))
    (t : Fin n) (b : Fin B) :
    (hashUniformBlockQubo m n k B).linear
      (inputIndex ((m+1)*n*B) (n*k) (hashBlockPrimaryWire m n B tag t b))=
      ((2^(2*b.val) : Nat) : Int) := by
  rw [hashUniformBlockQubo,hash_allocated_primary_diagonal]
  simp only [hash_uniform_primary_load]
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

/-- Every actual coordinate is covered by the nested primary packing or the
carry packing. The upper bound also holds for zero and one block. -/
theorem hash_uniform_all_diagonal_bound (m n k B : Nat) :
    ∀ i, (hashUniformBlockQubo m n k B).linear i≤(hashUniformBlockBudget B k : Int) := by
  intro i
  refine Fin.addCases ?_ ?_ i
  · intro p
    obtain ⟨u,b,rfl⟩ := addition_pair_index_surjective p
    obtain ⟨tag,t,rfl⟩ := addition_pair_index_surjective u
    change (hashUniformBlockQubo m n k B).linear
      (inputIndex _ _ (hashBlockPrimaryWire m n B tag t b))≤_
    rw [hash_uniform_primary_diagonal]
    apply Int.ofNat_le.mpr
    have hp := power_two_monotone (2*b.val) (2*B+2*(k-1)) (by have hb:=b.isLt; omega)
    exact Nat.le_trans hp (Nat.le_add_right _ _)
  · intro c
    obtain ⟨t,b,rfl⟩ := addition_pair_index_surjective c
    change (hashUniformBlockQubo m n k B).linear (auxIndex _ _ (additionPairIndex t b))≤_
    rw [hashUniformBlockQubo,hash_allocated_carry_diagonal_power]
    apply Int.ofNat_le.mpr
    have hb : b.val≤k-1 := by have hb:=b.isLt; omega
    have hp := power_two_monotone (2*B+2*b.val) (2*B+2*(k-1)) (by omega)
    have hq := power_two_monotone (2*b.val) (2*(k-1)) (by omega)
    by_cases h : t.val+1<n
    · simp only [h,↓reduceIte]
      exact Nat.add_le_add hp hq
    · simp only [h,↓reduceIte,Nat.add_zero]
      exact Nat.le_trans hp (Nat.le_add_right _ _)

/-- The actual Gram theorem supplies all pairs after the diagonal premises
have been proved from the distinct-primary/carry layout. -/
theorem hash_uniform_all_coefficient_bounds (m n k B : Nat) :
    (∀ i, ((hashUniformBlockQubo m n k B).linear i).natAbs≤hashUniformBlockBudget B k) ∧
    (∀ i j, i.val<j.val → ((hashUniformBlockQubo m n k B).pair i j).natAbs≤2*hashUniformBlockBudget B k) := by
  exact hash_allocated_coefficient_bound_from_diagonal m n k (fun _ => B) _ _
    (hashUniformBlockBudget B k) (hash_uniform_all_diagonal_bound m n k B)

/-- An actual internal high carry attains the bound, for every operand count. -/
theorem hash_uniform_high_carry_attains (m n k B : Nat) (hn : 2≤n) (hk : 1≤k) :
    ∃ i, (hashUniformBlockQubo m n k B).linear i=(hashUniformBlockBudget B k : Int) := by
  let t : Fin n := ⟨0,by omega⟩
  let b : Fin k := ⟨k-1,by omega⟩
  refine ⟨auxIndex _ _ (additionPairIndex t b),?_⟩
  rw [hashUniformBlockQubo,hash_allocated_carry_diagonal_power]
  have ht : t.val+1<n := by change 0+1<n; omega
  simp only [ht,↓reduceIte,b,hashUniformBlockBudget]

/-- Sharp symmetric maximum D: diagonals attain D and every sorted
polynomial pair has magnitude at most2D. No matrix entry is assumed. -/
theorem hash_uniform_sharp_symmetric_maximum (m n k B : Nat) (hn : 2≤n) (hk : 1≤k) :
    (∀ i, ((hashUniformBlockQubo m n k B).linear i).natAbs≤hashUniformBlockBudget B k) ∧
    (∀ i j, i.val<j.val → ((hashUniformBlockQubo m n k B).pair i j).natAbs≤2*hashUniformBlockBudget B k) ∧
    (∃ i, (hashUniformBlockQubo m n k B).linear i=(hashUniformBlockBudget B k : Int)) :=
  ⟨(hash_uniform_all_coefficient_bounds m n k B).1,
    (hash_uniform_all_coefficient_bounds m n k B).2,hash_uniform_high_carry_attains m n k B hn hk⟩

/-- Four-input/two-carry-bit block addition, including the merged internal+4. -/
theorem hash_four_input_uniform_sharp_maximum (n B : Nat) (hn : 2≤n) :
    (∀ i, ((hashUniformBlockQubo 4 n 2 B).linear i).natAbs≤2^(2*B+2)+4) ∧
    (∀ i j, i.val<j.val → ((hashUniformBlockQubo 4 n 2 B).pair i j).natAbs≤2*(2^(2*B+2)+4)) ∧
    (∃ i, (hashUniformBlockQubo 4 n 2 B).linear i=((2^(2*B+2)+4 : Nat) : Int)) :=
  hash_uniform_sharp_symmetric_maximum 4 n 2 B hn (by decide)

/-- Three-carry-bit block addition used for the five/six/seven-input SHA sums. -/
theorem hash_sha_uniform_sharp_maximum (m n B : Nat) (hn : 2≤n) :
    (∀ i, ((hashUniformBlockQubo m n 3 B).linear i).natAbs≤2^(2*B+4)+16) ∧
    (∀ i j, i.val<j.val → ((hashUniformBlockQubo m n 3 B).pair i j).natAbs≤2*(2^(2*B+4)+16)) ∧
    (∃ i, (hashUniformBlockQubo m n 3 B).linear i=((2^(2*B+4)+16 : Nat) : Int)) :=
  hash_uniform_sharp_symmetric_maximum m n 3 B hn (by decide)

end CryptoQUBO
