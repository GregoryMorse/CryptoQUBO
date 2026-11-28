module
public import CryptoQUBO.ShaBitDigestBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Network bit order within each byte; byte order is unchanged. -/
def hashByteBits (bytes : List ShaByte) : List Bool := bytes.flatMap shaVectorBits

theorem hash_byte_bits_length (bytes : List ShaByte) :
    (hashByteBits bytes).length = 8 * bytes.length := by
  induction bytes with
  | nil => rfl
  | cons b bs ih =>
    simp only [hashByteBits, List.flatMap_cons, List.length_append,
      sha_vector_bits_length] at *
    simp only [List.length_cons]
    omega

theorem hash_byte_bits_append (a b : List ShaByte) :
    hashByteBits (a ++ b) = hashByteBits a ++ hashByteBits b := by
  exact List.flatMap_append

theorem hash_byte_bits_getD (bytes : List ShaByte) (i : Nat) :
    (hashByteBits bytes).getD i false = (bytes.getD (i / 8) 0).getMsbD (i % 8) := by
  induction bytes generalizing i with
  | nil => simp [hashByteBits]
  | cons b bs ih =>
    change (shaVectorBits b ++ hashByteBits bs).getD i false = _
    by_cases h : i < 8
    · have hq : i / 8 = 0 := by omega
      have hr : i % 8 = i := by omega
      rw [List.getD, List.getElem?_append_left (by simpa only [sha_vector_bits_length] using h)]
      simp only [shaVectorBits, List.getElem?_ofFn, h, ↓reduceDIte, Option.getD_some,
        hq, hr, List.getD_cons_zero]
    · have hq : i / 8 = (i - 8) / 8 + 1 := by omega
      have hr : (i - 8) % 8 = i % 8 := by omega
      rw [List.getD, List.getElem?_append_right (by simpa only [sha_vector_bits_length] using (show 8 ≤ i by omega))]
      change (hashByteBits bs).getD (i - 8) false = _
      rw [ih, hq, hr]
      rfl

theorem hash_byte_bits_replicate_zero (n : Nat) :
    hashByteBits (List.replicate n 0) = List.replicate (8 * n) false := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change shaVectorBits (0 : ShaByte) ++ hashByteBits (List.replicate n 0) = _
    rw [ih]
    have hz : shaVectorBits (0 : ShaByte) = List.replicate 8 false := by decide +kernel
    rw [hz, List.replicate_append_replicate]
    congr 1
    omega

theorem hash_byte_bits_padding_marker :
    hashByteBits [BitVec.ofNat 8 128] = [true] ++ List.replicate 7 false := by
  decide +kernel

theorem hash_byte_bits_length_tail (n : Nat) :
    hashByteBits (shaBigEndianLengthBytes n) = shaFipsLengthBits n := by
  apply List.ext_getElem
  · simp only [hash_byte_bits_length, sha_big_endian_length_bytes_length,
      sha_fips_length_bits_length]
  · intro i hi hj
    have h : i < 64 := by simpa only [sha_fips_length_bits_length] using hj
    have hb : i / 8 < 8 := by omega
    have hr : i % 8 < 8 := by omega
    have he : 8 * (7 - i / 8) + (7 - i % 8) = 63 - i := by omega
    have left := hash_byte_bits_getD (shaBigEndianLengthBytes n) i
    simp only [List.getD, List.getElem?_eq_getElem hi, Option.getD_some] at left
    rw [left]
    have hg : (shaBigEndianLengthBytes n).getD (i / 8) 0 =
        BitVec.ofNat 8 ((BitVec.ofNat 64 n).toNat >>> (8 * (7 - i / 8))) := by
      unfold shaBigEndianLengthBytes
      rw [List.getD, List.getElem?_reverse (by simpa only [md5_length_bytes_length] using hb)]
      simp only [md5LengthBytes, List.length_ofFn, Nat.reduceSub,
        List.getElem?_ofFn, show 7 - i / 8 < 8 by omega, ↓reduceDIte, Option.getD_some]
    change ((shaBigEndianLengthBytes n).getD (i / 8) 0).getMsbD (i % 8) = _
    rw [hg]
    simp only [shaFipsLengthBits, List.getElem_ofFn]
    simp only [BitVec.getMsbD_eq_getLsbD, BitVec.getLsbD_ofNat,
      Nat.testBit_shiftRight, hr, h, decide_true, Bool.true_and, Nat.reduceSub]
    simp only [he, BitVec.toNat_ofNat,
      show 7 - i % 8 < 8 by omega, show 63 - i < 64 by omega]
    change (n % 2^64).testBit (63 - i) = n.testBit (63 - i)
    rw [Nat.testBit_mod_two_pow]
    simp only [show 63 - i < 64 by omega, decide_true, Bool.true_and]

theorem hash_byte_bits_sha_padding (message : List ShaByte) :
    hashByteBits (shaFipsBytePadding message) = shaFipsBitPadding (hashByteBits message) := by
  have hc := sha_byte_bit_padding_count message.length
  have hz : md5ZeroBitCount (8 * message.length) = 7 + 8 * md5ZeroByteCount message.length := by omega
  simp only [shaFipsBytePadding, hash_byte_bits_append, hash_byte_bits_padding_marker,
    hash_byte_bits_replicate_zero, hash_byte_bits_length_tail, shaFipsBitPadding,
    hash_byte_bits_length, Nat.mul_comm message.length 8, hz,
    ← List.replicate_append_replicate, List.append_assoc]

theorem hash_bitvec_append_nat {n m : Nat} (a : BitVec n) (b : BitVec m) :
    (a ++ b).toNat = a.toNat * 2^m + b.toNat := by
  rw [BitVec.toNat_append, ← Nat.shiftLeft_add_eq_or_of_lt b.isLt, Nat.shiftLeft_eq]

theorem hash_byte_bits_sha_word (bytes : List ShaByte) (offset : Nat) :
    shaBitsVector 32 (hashByteBits bytes) (8 * offset) = shaBigEndianWord bytes offset := by
  let a := bytes.getD offset 0
  let b := bytes.getD (offset + 1) 0
  let c := bytes.getD (offset + 2) 0
  let d := bytes.getD (offset + 3) 0
  have hp : shaBigEndianWord bytes offset = ((a ++ b) ++ c) ++ d := by
    apply BitVec.eq_of_toNat_eq
    simp only [shaBigEndianWord, BitVec.toNat_ofNat, hash_bitvec_append_nat, Nat.reducePow]
    have ha := a.isLt
    have hb := b.isLt
    have hc := c.isLt
    have hd := d.isLt
    change (16777216 * a.toNat + 65536 * b.toNat + 256 * c.toNat + d.toNat) % 4294967296 = _
    omega
  rw [hp]
  apply BitVec.eq_of_getMsbD_eq
  intro i hi
  rw [sha_bits_vector_bit 32 _ _ ⟨i,hi⟩, hash_byte_bits_getD]
  simp only [BitVec.getMsbD_append]
  have hq : (8 * offset + i) / 8 = offset + i / 8 := by omega
  have hr : (8 * offset + i) % 8 = i % 8 := by omega
  rw [hq, hr]
  by_cases h24 : 24 ≤ i
  · have hq' : i / 8 = 3 := by omega
    have hr' : i % 8 = i - 24 := by omega
    simp only [h24, ↓reduceIte, hq', hr', d]
  · by_cases h16 : 16 ≤ i
    · have hq' : i / 8 = 2 := by omega
      have hr' : i % 8 = i - 16 := by omega
      simp only [h24, h16, ↓reduceIte, hq', hr', c]
    · by_cases h8 : 8 ≤ i
      · have hq' : i / 8 = 1 := by omega
        have hr' : i % 8 = i - 8 := by omega
        simp only [h24, h16, h8, ↓reduceIte, hq', hr', b]
      · have hq' : i / 8 = 0 := by omega
        have hr' : i % 8 = i := by omega
        simp only [h24, h16, h8, ↓reduceIte, hq', hr', Nat.add_zero, a]

theorem hash_byte_bits_sha_blocks (bytes : List ShaByte) :
    shaBitBlocks (hashByteBits bytes) = shaByteBlocks bytes := by
  have hl : (hashByteBits bytes).length / 512 = bytes.length / 64 := by
    rw [hash_byte_bits_length]
    omega
  unfold shaBitBlocks shaByteBlocks
  apply List.ext_getElem
  · simp only [List.length_ofFn, hl]
  · intro i hi hj
    simp only [List.getElem_ofFn]
    funext word
    have ho : 512 * i + 32 * word.val = 8 * (64 * i + 4 * word.val) := by omega
    rw [ho, hash_byte_bits_sha_word]

theorem hash_byte_bits_sha1_digest (message : List ShaByte) :
    sha1FipsBitDigest (hashByteBits message) =
      if message.length * 8 < 2^64 then some (sha1FipsByteDigest message) else none := by
  simp only [sha1FipsBitDigest, hash_byte_bits_length, Nat.mul_comm 8 message.length]
  rw [← hash_byte_bits_sha_padding, hash_byte_bits_sha_blocks]
  rfl

theorem hash_byte_bits_sha256_digest (message : List ShaByte) :
    sha256FipsBitDigest (hashByteBits message) =
      if message.length * 8 < 2^64 then some (sha256FipsByteDigest message) else none := by
  simp only [sha256FipsBitDigest, hash_byte_bits_length, Nat.mul_comm 8 message.length]
  rw [← hash_byte_bits_sha_padding, hash_byte_bits_sha_blocks]
  rfl

theorem hash_byte_bits_sha1_python (message : List ShaByte) :
    sha1ModelBitDigest (hashByteBits message) = sha1PythonByteDigest message := by
  rw [sha1_model_all_bits, hash_byte_bits_sha1_digest, sha1_python_byte_digest]

theorem hash_byte_bits_sha256_python (message : List ShaByte) :
    sha256ModelBitDigest (hashByteBits message) = sha256PythonByteDigest message := by
  rw [sha256_model_all_bits, hash_byte_bits_sha256_digest, sha256_python_byte_digest]

end CryptoQUBO
