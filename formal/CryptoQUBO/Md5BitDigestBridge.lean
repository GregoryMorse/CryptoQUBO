module
public import CryptoQUBO.HashByteBitBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Complete bytes, with MSB-first bits inside every byte. -/
def hashBitsBytes (bits : List Bool) : List ShaByte :=
  List.ofFn (fun i : Fin (bits.length / 8) => shaBitsVector 8 bits (8 * i.val))

theorem hash_bits_bytes_length (bits : List Bool) :
    (hashBitsBytes bits).length = bits.length / 8 := by
  simp only [hashBitsBytes, List.length_ofFn]

theorem hash_bits_bytes_byte_roundtrip (bytes : List ShaByte) :
    hashBitsBytes (hashByteBits bytes) = bytes := by
  apply List.ext_getElem
  · rw [hash_bits_bytes_length, hash_byte_bits_length]
    omega
  · intro i hi hj
    simp only [hashBitsBytes, List.getElem_ofFn]
    apply BitVec.eq_of_getMsbD_eq
    intro j h
    rw [sha_bits_vector_bit 8 _ _ ⟨j,h⟩, hash_byte_bits_getD]
    have hq : (8 * i + j) / 8 = i := by omega
    have hr : (8 * i + j) % 8 = j := by omega
    rw [hq, hr]
    simp only [List.getD, List.getElem?_eq_getElem hj, Option.getD_some]

theorem hash_bits_bytes_bit_roundtrip (bits : List Bool) (aligned : bits.length % 8 = 0) :
    hashByteBits (hashBitsBytes bits) = bits := by
  apply List.ext_getElem
  · rw [hash_byte_bits_length, hash_bits_bytes_length]
    omega
  · intro i hi hj
    have hq : i / 8 < bits.length / 8 := by omega
    have hr : i % 8 < 8 := by omega
    have left := hash_byte_bits_getD (hashBitsBytes bits) i
    simp only [List.getD, List.getElem?_eq_getElem hi, Option.getD_some] at left
    rw [left]
    simp only [hashBitsBytes, List.getElem?_ofFn, hq, ↓reduceDIte, Option.getD_some]
    rw [sha_bits_vector_bit 8 _ _ ⟨i % 8,hr⟩]
    have he : 8 * (i / 8) + i % 8 = i := by omega
    rw [he]
    simp only [List.getD, List.getElem?_eq_getElem hj, Option.getD_some]

/-- RFC1321 bit padding: retained message, one bit, zero bits, then eight
little-endian length bytes. The existing prefix-only definition is unchanged. -/
def md5RFCFullBitPadding (message : List Bool) : List Bool :=
  md5RFCBitPadding message ++ hashByteBits (md5LengthBytes message.length)

theorem md5_full_bit_padding_length (message : List Bool) :
    (md5RFCFullBitPadding message).length =
      message.length + 1 + md5ZeroBitCount message.length + 64 := by
  simp only [md5RFCFullBitPadding, List.length_append, md5_rfc_bit_padding_length,
    hash_byte_bits_length, md5_length_bytes_length]

theorem md5_full_bit_padding_blocks (message : List Bool) :
    (md5RFCFullBitPadding message).length % 512 = 0 := by
  rw [md5_full_bit_padding_length]
  have h := md5_rfc_bit_padding_alignment message
  rw [md5_rfc_bit_padding_length] at h
  exact h

theorem md5_full_bit_padding_pack_exact (message : List Bool) :
    hashByteBits (hashBitsBytes (md5RFCFullBitPadding message)) = md5RFCFullBitPadding message := by
  apply hash_bits_bytes_bit_roundtrip
  have h := md5_full_bit_padding_blocks message
  omega

theorem md5_full_bit_padding_length_tail (n : Nat) :
    hashBitsBytes (hashByteBits (md5LengthBytes n)) = md5LengthBytes (n % 2^64) := by
  rw [hash_bits_bytes_byte_roundtrip, md5_length_bytes_mod]

theorem md5_full_bit_padding_byte_agreement (message : List Md5Byte) :
    hashByteBits (md5RFCBytePadding message) = md5RFCFullBitPadding (hashByteBits message) := by
  have hc := md5_byte_padding_bit_count message.length
  have hz : md5ZeroBitCount (8 * message.length) = 7 + 8 * md5ZeroByteCount message.length := by omega
  simp only [md5RFCBytePadding, hash_byte_bits_append, hash_byte_bits_padding_marker,
    hash_byte_bits_replicate_zero, md5RFCFullBitPadding, md5RFCBitPadding,
    hash_byte_bits_length, Nat.mul_comm message.length 8, hz,
    ← List.replicate_append_replicate, List.append_assoc]

def md5BitBlocks (bits : List Bool) : List (Fin 16 → Md5Word) :=
  md5ByteBlocks (hashBitsBytes bits)

theorem md5_bit_blocks_byte_agreement (bytes : List Md5Byte) :
    md5BitBlocks (hashByteBits bytes) = md5ByteBlocks bytes := by
  rw [md5BitBlocks, hash_bits_bytes_byte_roundtrip]

theorem md5_bit_blocks_length (bits : List Bool) :
    (md5BitBlocks bits).length = bits.length / 512 := by
  rw [md5BitBlocks, md5_byte_blocks_length, hash_bits_bytes_length]
  omega

theorem md5_full_bit_padding_no_trailing (message : List Bool) :
    (md5BitBlocks (md5RFCFullBitPadding message)).length * 512 =
      (md5RFCFullBitPadding message).length := by
  rw [md5_bit_blocks_length]
  have h := md5_full_bit_padding_blocks message
  omega

/-- RFC MD5 is defined on every finite bit message, retaining the low64 length
bits. This is not a claim that Python's byte-only API accepts bitstrings. -/
def md5RFCBitDigest (message : List Bool) : List Char :=
  md5HexBytes (md5DigestBytes (md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding message))))

def md5ModelBitDigest (message : List Bool) : List Char :=
  md5HexBytes (md5DigestBytes (md5PythonBlocks (md5BitBlocks (md5RFCFullBitPadding message))))

theorem md5_model_all_bits (message : List Bool) :
    md5ModelBitDigest message = md5RFCBitDigest message := by
  rw [md5ModelBitDigest, md5_python_all_blocks]
  rfl

theorem md5_rfc_bit_digest_length (message : List Bool) :
    (md5RFCBitDigest message).length = 32 := by
  rw [md5RFCBitDigest, md5_hex_bytes_length, md5_digest_bytes_length]

theorem md5_bit_digest_byte_agreement (message : List Md5Byte) :
    md5RFCBitDigest (hashByteBits message) = md5RFCByteDigest message := by
  rw [md5RFCBitDigest, ← md5_full_bit_padding_byte_agreement, md5_bit_blocks_byte_agreement]
  rfl

theorem md5_model_bit_digest_python_byte_agreement (message : List Md5Byte) :
    md5PythonByteDigest message =
      if message.length * 8 < 2^64 then some (md5ModelBitDigest (hashByteBits message)) else none := by
  rw [md5_model_all_bits, md5_bit_digest_byte_agreement, md5_python_byte_digest]

end CryptoQUBO
