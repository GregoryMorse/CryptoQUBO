module
public import CryptoQUBO.HashMixedRadixWordBlocks
public import CryptoQUBO.OlderCoveringSelection
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def hashFlatWord (W : Nat) (bits : Assignment W) : BitVec W :=
  BitVec.ofNat W (binaryValue W bits)

def hashWordBits (W : Nat) (word : BitVec W) : Assignment W :=
  fun i => word.getLsbD i.val

/-- Reuse the accepted ordinary-binary decoder rather than reprove it. -/
theorem hash_flat_word_bits (W : Nat) (bits : Assignment W) :
    hashWordBits W (hashFlatWord W bits) = bits := by
  funext i
  change Nat.testBit (binaryValue W bits % 2^W) i.val = bits i
  rw [Nat.mod_eq_of_lt (binaryValue_bound W bits)]
  exact congrFun (covering_source_bits_binary_value W bits) i

theorem hash_word_bits_value (W : Nat) (word : BitVec W) :
    binaryValue W (hashWordBits W word) = word.toNat :=
  covering_binary_value_source_bits W word.toNat word.isLt

theorem hash_word_bits_flat_word (W : Nat) (word : BitVec W) :
    hashFlatWord W (hashWordBits W word) = word := by
  apply BitVec.eq_of_toNat_eq
  rw [hashFlatWord, BitVec.toNat_ofNat, hash_word_bits_value, Nat.mod_eq_of_lt word.isLt]

/-- Concatenation keeps the first assignment at the least significant end. -/
theorem hash_binary_value_join (p q : Nat) (a : Assignment p) (b : Assignment q) :
    binaryValue (p+q) (joinAssignment a b) = binaryValue p a + 2^p * binaryValue q b := by
  let v := binaryValue p a + 2^p * binaryValue q b
  have hp := binaryValue_bound p a
  have hq := binaryValue_bound q b
  have hm := Nat.mul_le_mul_left (2^p) (show binaryValue q b+1 ≤ 2^q by omega)
  simp only [Nat.mul_add, Nat.mul_one] at hm
  have hv : v < 2^(p+q) := by
    dsimp [v]
    rw [Nat.pow_add]
    omega
  have hb : coveringSourceBits (p+q) v = joinAssignment a b := by
    funext i
    change Nat.testBit (binaryValue p a + 2^p * binaryValue q b) i.val = _
    rw [Nat.add_comm, Nat.testBit_two_pow_mul_add _ hp]
    by_cases hi : i.val < p
    · simp only [hi, ↓reduceIte, joinAssignment, ↓reduceDIte]
      exact congrFun (covering_source_bits_binary_value p a) ⟨i.val, hi⟩
    · simp only [hi, ↓reduceIte, joinAssignment, ↓reduceDIte]
      exact congrFun (covering_source_bits_binary_value q b) ⟨i.val-p, by have h := i.isLt; omega⟩
  rw [←hb, covering_binary_value_source_bits (p+q) v hv]

def hashFlattenBlocks : (n : Nat) → (w : Fin n → Nat) →
    ((i : Fin n) → Assignment (w i)) → Assignment (hashTotalWidth n w)
  | 0, _, _ => fun i => Fin.elim0 i
  | n+1, w, bits => joinAssignment (bits 0)
      (hashFlattenBlocks n (fun i => w i.succ) (fun i => bits i.succ))

theorem hash_flatten_blocks_value (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    binaryValue (hashTotalWidth n w) (hashFlattenBlocks n w bits) =
      hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashTotalWidth, hashFlattenBlocks, hash_binary_value_join, hashMixedValue, ih]

theorem hash_block_word_flatten (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    hashBlockWord n w bits = hashFlatWord (hashTotalWidth n w) (hashFlattenBlocks n w bits) := by
  apply BitVec.eq_of_toNat_eq
  rw [hash_block_word_toNat, hashFlatWord, BitVec.toNat_ofNat,
    Nat.mod_eq_of_lt (binaryValue_bound _ _), hash_flatten_blocks_value]

theorem hash_block_word_canonical_bits (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    hashWordBits (hashTotalWidth n w) (hashBlockWord n w bits) = hashFlattenBlocks n w bits := by
  rw [hash_block_word_flatten, hash_flat_word_bits]

/-- Every physical block bit has its exact finite position in the whole word. -/
def hashBlockBitIndex : (n : Nat) → (w : Fin n → Nat) →
    (i : Fin n) → Fin (w i) → Fin (hashTotalWidth n w)
  | 0, _, i => Fin.elim0 i
  | n+1, w, i => Fin.cases
      (fun d => inputIndex (w 0) (hashTotalWidth n (fun j => w j.succ)) d)
      (fun j d => auxIndex (w 0) (hashTotalWidth n (fun j => w j.succ))
        (hashBlockBitIndex n (fun j => w j.succ) j d)) i

theorem hash_flatten_blocks_index (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) (i : Fin n) (d : Fin (w i)) :
    hashFlattenBlocks n w bits (hashBlockBitIndex n w i d) = bits i d := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    revert d
    refine Fin.cases ?_ (fun j => ?_) i
    · intro d
      exact joinAssignment_input _ _ d
    · intro d
      change joinAssignment (bits 0)
        (hashFlattenBlocks n (fun j => w j.succ) (fun j => bits j.succ))
        (auxIndex (w 0) (hashTotalWidth n (fun j => w j.succ))
          (hashBlockBitIndex n (fun j => w j.succ) j d)) = bits j.succ d
      rw [joinAssignment_aux]
      exact ih (fun j => w j.succ) (fun j => bits j.succ) j d

theorem hash_block_word_getLsbD (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) (i : Fin n) (d : Fin (w i)) :
    (hashBlockWord n w bits).getLsbD (hashBlockBitIndex n w i d).val = bits i d := by
  change hashWordBits _ _ (hashBlockBitIndex n w i d) = _
  rw [hash_block_word_canonical_bits]
  exact hash_flatten_blocks_index n w bits i d

/-- Independent Boolean meanings of all four MD5 round functions. -/
def md5BitFunction : Md5Kind → Bool → Bool → Bool → Bool
  | .f, b,c,d => (b && c) || (!b && d)
  | .g, b,c,d => (b && d) || (c && !d)
  | .h, b,c,d => (b ^^ c) ^^ d
  | .i, b,c,d => c ^^ (b || !d)

theorem md5_reference_function_bit (kind : Md5Kind) (b c d : Md5Word) (i : Fin 32) :
    (md5ReferenceFunction kind b c d).getLsbD i.val =
      md5BitFunction kind (b.getLsbD i.val) (c.getLsbD i.val) (d.getLsbD i.val) := by
  cases kind <;> simp [md5ReferenceFunction, md5BitFunction, i.isLt]

theorem md5_source_function_bit (kind : Md5Kind) (b c d : Md5Word) (i : Fin 32) :
    (md5SourceFunction kind b c d).getLsbD i.val =
      md5BitFunction kind (b.getLsbD i.val) (c.getLsbD i.val) (d.getLsbD i.val) := by
  rw [md5_source_function]
  exact md5_reference_function_bit kind b c d i

def hashRotateBitIndex (W s : Nat) (hs : s < W) (i : Fin W) : Fin W :=
  if h : i.val < s then ⟨W-s+i.val, by omega⟩ else ⟨i.val-s, by omega⟩

theorem hash_word_rotate_bit (W s : Nat) (hs : s < W) (word : BitVec W) (i : Fin W) :
    (word.rotateLeft s).getLsbD i.val = word.getLsbD (hashRotateBitIndex W s hs i).val := by
  rw [BitVec.getLsbD_rotateLeft_of_le hs]
  by_cases hi : i.val < s <;> simp [hashRotateBitIndex, hi, i.isLt]

theorem md5_source_rotate_bit (s : Nat) (hs : s < 32) (word : Md5Word) (i : Fin 32) :
    (md5SourceRotate word s).getLsbD i.val = word.getLsbD (hashRotateBitIndex 32 s hs i).val := by
  rw [md5_source_rotate word s hs]
  exact hash_word_rotate_bit 32 s hs word i

end CryptoQUBO
