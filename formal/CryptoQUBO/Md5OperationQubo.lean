module
public import CryptoQUBO.Md5WordFunctionQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Recover block bits by indexing the canonical flat word, without padding. -/
theorem hash_block_word_of_flat_bits (n : Nat) (w : Fin n → Nat)
    (bits : Assignment (hashTotalWidth n w)) :
    hashBlockWord n w (fun i d => bits (hashBlockBitIndex n w i d)) =
      hashFlatWord (hashTotalWidth n w) bits := by
  obtain ⟨blocks, hb⟩ := hash_block_word_surjective n w (hashFlatWord _ bits)
  have hi : ∀ i d, blocks i d = bits (hashBlockBitIndex n w i d) := by
    intro i d
    have h := congrArg (fun word => word.getLsbD (hashBlockBitIndex n w i d).val) hb
    rw [hash_block_word_getLsbD] at h
    exact h.trans (congrFun (hash_flat_word_bits _ bits) (hashBlockBitIndex n w i d))
  have heq : blocks = (fun i d => bits (hashBlockBitIndex n w i d)) := by
    funext i d
    exact hi i d
  rw [← heq]
  exact hb

def hashFlatWordAdditionConstraint {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → Fin (hashTotalWidth n w) → Fin P)
    (out : Fin (hashTotalWidth n w) → Fin P) : CompiledConstraint P where
  auxiliaryCount := n*k
  qubo := hashMixedAllocatedQubo m n k w
    (fun j i d => a j (hashBlockBitIndex n w i d))
    (fun i d => out (hashBlockBitIndex n w i d))
  relation := fun x => hashWordSum (hashTotalWidth n w) m
    (fun j => hashFlatWord _ (fun i => x (a j i))) = hashFlatWord _ (fun i => x (out i))
  certificate := by
    have he := hash_mixed_allocated_word_sum_encodes m n k hm hk w
      (fun j i d => a j (hashBlockBitIndex n w i d))
      (fun i d => out (hashBlockBitIndex n w i d))
    refine ⟨he.nonnegative, ?_⟩
    intro x
    have hwords : ∀ j, hashBlockWord n w (fun i d => x (a j (hashBlockBitIndex n w i d))) =
        hashFlatWord _ (fun i => x (a j i)) := fun j =>
      hash_block_word_of_flat_bits n w (fun i => x (a j i))
    have hout := hash_block_word_of_flat_bits n w (fun i => x (out i))
    simpa only [hwords, hout] using he.zero_iff x

/-- The two manuscript MD5 layouts, including the final two-bit B6 block. -/
def md5WordAdditionConstraint {P : Nat} (b6 : Bool) (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k)
    (a : Fin m → Fin 32 → Fin P) (out : Fin 32 → Fin P) : CompiledConstraint P :=
  if b6 then hashFlatWordAdditionConstraint m 6 k hm hk md5B6BlockWidth a out
  else hashFlatWordAdditionConstraint m 32 k hm hk (fun _ => 1) a out

theorem md5_word_addition_relation {P : Nat} (b6 : Bool) (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (a : Fin m → Fin 32 → Fin P)
    (out : Fin 32 → Fin P) (x : Assignment P) :
    (md5WordAdditionConstraint b6 m k hm hk a out).relation x ↔
      hashWordSum 32 m (fun j => hashFlatWord 32 (fun i => x (a j i))) =
        hashFlatWord 32 (fun i => x (out i)) := by
  cases b6 <;> rfl

/-- Three private words: function result, four-input sum, rotated sum. -/
def md5InternalBitIndex : Fin 3 → Fin 32 → Fin 96 :=
  Fin.cases (inputIndex 32 64)
    (Fin.cases (fun i => auxIndex 32 64 (inputIndex 32 32 i))
      (fun _ i => auxIndex 32 64 (auxIndex 32 32 i)))

def md5OperationWord (r : Assignment 96) (j : Fin 3) : Md5Word :=
  hashFlatWord 32 (fun i => r (md5InternalBitIndex j i))

def md5LiftExternal {P : Nat} (wire : Fin 32 → Fin P) : Fin 32 → Fin ((P+96)+32) :=
  fun i => inputIndex (P+96) 32 (inputIndex P 96 (wire i))

def md5LiftInternal (P : Nat) (j : Fin 3) : Fin 32 → Fin ((P+96)+32) :=
  fun i => inputIndex (P+96) 32 (auxIndex P 96 (md5InternalBitIndex j i))

def md5FourWords {P : Nat} (f a k m : Fin 32 → Fin P) : Fin 4 → Fin 32 → Fin P :=
  Fin.cases f (Fin.cases a (Fin.cases k (fun _ => m)))

def md5OperationConstraints {P : Nat} (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : List (CompiledConstraint ((P+96)+32)) :=
  [md5FunctionWordConstraint op.kind (md5LiftExternal b) (md5LiftExternal c)
      (md5LiftExternal d) (md5LiftInternal P 0),
   md5WordAdditionConstraint b6 4 2 (by omega) (by decide)
      (md5FourWords (md5LiftInternal P 0) (md5LiftExternal a)
        (auxIndex (P+96) 32) (md5LiftExternal message)) (md5LiftInternal P 1),
   md5RotationWordConstraint op.shift hs (md5LiftInternal P 1) (md5LiftInternal P 2),
   md5WordAdditionConstraint b6 2 1 (by omega) (by decide)
      (Fin.cases (md5LiftExternal b) (fun _ => md5LiftInternal P 2)) (md5LiftExternal out)]

def md5OperationWordsRelation {P : Nat} (op : Md5Operation)
    (a b c d message out : Fin 32 → Fin P) (x : Assignment P) (f s r : Md5Word) : Prop :=
  f = md5ReferenceFunction op.kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i))) ∧
  ((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
      hashFlatWord 32 (fun i => x (message i)) = s ∧
  r = s.rotateLeft op.shift ∧
  hashFlatWord 32 (fun i => x (b i)) + r = hashFlatWord 32 (fun i => x (out i))

theorem md5_operation_constraints_relation {P : Nat} (b6 : Bool)
    (op : Md5Operation) (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment 96) :
    (∀ q ∈ md5OperationConstraints b6 op hs a b c d message out,
      q.relation (joinAssignment (joinAssignment x r)
        (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)))) ↔
      md5OperationWordsRelation op a b c d message out x
        (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2) := by
  have h0 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 0 = f := fun _ _ _ _ => rfl
  have h1 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 1 = a := fun _ _ _ _ => rfl
  have h2 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 2 = k := fun _ _ _ _ => rfl
  have h3 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 3 = m := fun _ _ _ _ => rfl
  have ht : ∀ (b r : Fin 32 → Fin ((P+96)+32)),
      Fin.cases b (fun _ : Fin 1 => r) (1 : Fin 2) = r := fun _ _ => rfl
  simp only [md5OperationConstraints, List.forall_mem_cons,
    md5_word_addition_relation, md5FunctionWordConstraint,
    md5RotationWordConstraint, hash_word_sum_four, hash_word_sum_two,
    h0, h1, h2, h3, ht, Fin.cases_zero]
  simp only [md5LiftExternal, md5LiftInternal, joinAssignment_input,
    joinAssignment_aux, hash_word_bits_flat_word]
  constructor
  · rintro ⟨hf, hsum, hrot, hout, _⟩
    exact ⟨hf, hsum, hrot, hout⟩
  · rintro ⟨hf, hsum, hrot, hout⟩
    exact ⟨hf, hsum, hrot, hout, List.forall_mem_nil _⟩

/-- Internal words are constructed from arbitrary inputs; no reverse/model premise. -/
theorem md5_operation_internal_witnesses {P : Nat} (op : Md5Operation)
    (a b c d message out : Fin 32 → Fin P) (x : Assignment P) :
    (∃ r : Assignment 96, md5OperationWordsRelation op a b c d message out x
      (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2)) ↔
      hashFlatWord 32 (fun i => x (out i)) = md5ReferenceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i))) := by
  constructor
  · rintro ⟨r, hf, hsum, hrot, hout⟩
    rw [hrot, ← hsum, hf, md5_word_sum_order] at hout
    exact hout.symm
  · intro hx
    let f := md5ReferenceFunction op.kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
    let s := ((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
      hashFlatWord 32 (fun i => x (message i))
    let r := s.rotateLeft op.shift
    let bits := joinAssignment (hashWordBits 32 f)
      (joinAssignment (hashWordBits 32 s) (hashWordBits 32 r))
    have hf : md5OperationWord bits 0 = f := by
      change hashFlatWord 32 (fun i => bits (inputIndex 32 64 i)) = f
      simpa only [bits, joinAssignment_input] using hash_word_bits_flat_word 32 f
    have hsum : md5OperationWord bits 1 = s := by
      change hashFlatWord 32 (fun i => bits (auxIndex 32 64 (inputIndex 32 32 i))) = s
      simpa only [bits, joinAssignment_aux, joinAssignment_input] using hash_word_bits_flat_word 32 s
    have hrot : md5OperationWord bits 2 = r := by
      change hashFlatWord 32 (fun i => bits (auxIndex 32 64 (auxIndex 32 32 i))) = r
      simpa only [bits, joinAssignment_aux] using hash_word_bits_flat_word 32 r
    refine ⟨bits, ?_⟩
    rw [hf, hsum, hrot]
    refine ⟨rfl, rfl, rfl, ?_⟩
    change hashFlatWord 32 (fun i => x (b i)) +
      (((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
        hashFlatWord 32 (fun i => x (message i))).rotateLeft op.shift = _
    rw [md5_word_sum_order]
    exact hx.symm

def md5OperationAuxiliaryCount {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) : Nat :=
  96 + constraintFamilyAuxiliaryCount (md5OperationConstraints b6 op hs a b c d message out)

/-- Literal QUBO composition, with constant folding before internal-word hiding. -/
def md5OperationQubo {P : Nat} (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) :
    Quadratic (P + md5OperationAuxiliaryCount b6 op hs a b c d message out) :=
  existentialPrimaryQubo P 96 _
    (restrictPrimaryQubo (P+96) 32 _ (hashWordBits 32 (BitVec.ofNat 32 op.addConstant))
      (constraintFamilyQubo (md5OperationConstraints b6 op hs a b c d message out)))

theorem md5_operation_qubo_encodes {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCount b6 op hs a b c d message out)) =>
        (md5OperationQubo b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5ReferenceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  have family := constraint_family_encodes (md5OperationConstraints b6 op hs a b c d message out)
  have restricted := restrict_primary_encodes (P+96) 32 _
    (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)) _ _ family
  have hidden := existential_primary_encodes P 96 _ _ _ restricted
  refine ⟨hidden.nonnegative, ?_⟩
  intro x
  exact (hidden.zero_iff x).trans ((exists_congr (fun r => md5_operation_constraints_relation b6 op hs a b c d message out x r)).trans
    (md5_operation_internal_witnesses op a b c d message out x))

theorem md5_operation_qubo_source_encodes {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCount b6 op hs a b c d message out)) =>
        (md5OperationQubo b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5SourceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  simpa only [md5_source_update op hs] using md5_operation_qubo_encodes b6 op hs a b c d message out

end CryptoQUBO
