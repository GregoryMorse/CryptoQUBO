module
public import CryptoQUBO.ShaBytePaddingCodec
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def shaVectorBits {width : Nat} (word : BitVec width) : List Bool :=
  List.ofFn (fun i : Fin width => word.getMsbD i.val)
def shaBitsVector (width : Nat) (bits : List Bool) (offset : Nat) : BitVec width :=
  (BitVec.ofBoolListBE (List.ofFn (fun i : Fin width => bits.getD (offset+i.val) false))).cast (by simp)

theorem sha_vector_bits_length {width : Nat} (word : BitVec width) : (shaVectorBits word).length=width := by
  simp only [shaVectorBits,List.length_ofFn]
theorem sha_bits_vector_bit (width : Nat) (bits : List Bool) (offset : Nat) (i : Fin width) :
    (shaBitsVector width bits offset).getMsbD i.val=bits.getD (offset+i.val) false := by
  unfold shaBitsVector
  rw [BitVec.getMsbD_cast,BitVec.getMsbD_ofBoolListBE]
  simp [List.getD,i.isLt]
theorem sha_vector_bits_roundtrip {width : Nat} (word : BitVec width) :
    shaBitsVector width (shaVectorBits word) 0=word := by
  apply BitVec.eq_of_getMsbD_eq
  intro i hi
  rw [sha_bits_vector_bit width _ 0 ⟨i,hi⟩]
  simp [shaVectorBits,List.getD,hi]
theorem sha_vector_bits_injective {width : Nat} (a b : BitVec width) :
    shaVectorBits a=shaVectorBits b ↔ a=b := by
  constructor
  · intro h
    have he := congrArg (fun bits => shaBitsVector width bits 0) h
    simpa only [sha_vector_bits_roundtrip] using he
  · intro h;rw [h]

theorem sha_fips_length_bits_decode (bits : Nat) :
    shaBitsVector 64 (shaFipsLengthBits bits) 0=BitVec.ofNat 64 bits := by
  exact sha_vector_bits_roundtrip (BitVec.ofNat 64 bits)
theorem sha_fips_length_bits_exact (bits : Nat) (h : bits<2^64) :
    (shaBitsVector 64 (shaFipsLengthBits bits) 0).toNat=bits := by
  rw [sha_fips_length_bits_decode,BitVec.toNat_ofNat,Nat.mod_eq_of_lt h]

def shaBitBlocks (bits : List Bool) : List ShaBlock :=
  List.ofFn (fun chunk : Fin (bits.length/512) =>
    fun word : Fin 16 => shaBitsVector 32 bits (512*chunk.val+32*word.val))
theorem sha_bit_blocks_length (bits : List Bool) : (shaBitBlocks bits).length=bits.length/512 := by
  simp only [shaBitBlocks,List.length_ofFn]
theorem sha_bit_block_word_bounds (bits : List Bool) (chunk : Fin (bits.length/512))
    (word : Fin 16) (bitIndex : Fin 32) : 512*chunk.val+32*word.val+bitIndex.val<bits.length := by
  have hc := chunk.isLt
  have hw := word.isLt
  have hb := bitIndex.isLt
  omega
theorem sha_bit_padding_no_trailing (message : List Bool) :
    (shaBitBlocks (shaFipsBitPadding message)).length*512=(shaFipsBitPadding message).length := by
  rw [sha_bit_blocks_length]
  have h := sha_fips_bit_padding_blocks message
  omega

/-- Word-algorithm model on all FIPS bit messages, not the byte-only Python API. -/
def sha1ModelBitDigest (message : List Bool) : Option (List Char) :=
  (shaFipsBitPaddingInDomain message).map (fun padded => md5HexBytes
    (sha1DigestBytes ((shaBitBlocks padded).foldl sha1PythonIntegerCompress sha1PythonInitial)))
def sha256ModelBitDigest (message : List Bool) : Option (List Char) :=
  (shaFipsBitPaddingInDomain message).map (fun padded => md5HexBytes
    (sha256DigestBytes ((shaBitBlocks padded).foldl sha256PythonIntegerCompress sha256PythonInitial)))
def sha1FipsBitDigest (message : List Bool) : Option (List Char) :=
  if message.length<2^64 then some (md5HexBytes
    (sha1DigestBytes (sha1FipsBlocks (shaBitBlocks (shaFipsBitPadding message))))) else none
def sha256FipsBitDigest (message : List Bool) : Option (List Char) :=
  if message.length<2^64 then some (md5HexBytes
    (sha256DigestBytes (sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding message))))) else none

theorem sha1_model_all_bits (message : List Bool) : sha1ModelBitDigest message=sha1FipsBitDigest message := by
  unfold sha1ModelBitDigest shaFipsBitPaddingInDomain sha1FipsBitDigest
  split <;> simp only [Option.map_some,Option.map_none,sha1_python_integer_all_blocks,
    sha1_python_initial_fips,sha1FipsBlocks]
theorem sha256_model_all_bits (message : List Bool) : sha256ModelBitDigest message=sha256FipsBitDigest message := by
  unfold sha256ModelBitDigest shaFipsBitPaddingInDomain sha256FipsBitDigest
  split <;> simp only [Option.map_some,Option.map_none,sha256_python_integer_all_blocks,
    sha256_python_initial_fips,sha256FipsBlocks]
theorem sha1_bit_digest_domain (message : List Bool) :
    (∃ digest,sha1FipsBitDigest message=some digest) ↔ message.length<2^64 := by
  unfold sha1FipsBitDigest
  split <;> simp_all
theorem sha256_bit_digest_domain (message : List Bool) :
    (∃ digest,sha256FipsBitDigest message=some digest) ↔ message.length<2^64 := by
  unfold sha256FipsBitDigest
  split <;> simp_all
theorem sha1_bit_digest_length (message : List Bool) (digest : List Char)
    (h : sha1FipsBitDigest message=some digest) : digest.length=40 := by
  unfold sha1FipsBitDigest at h
  split at h
  · simp only [Option.some.injEq] at h
    rw [←h,md5_hex_bytes_length,sha1_digest_bytes_length]
  · contradiction
theorem sha256_bit_digest_length (message : List Bool) (digest : List Char)
    (h : sha256FipsBitDigest message=some digest) : digest.length=64 := by
  unfold sha256FipsBitDigest at h
  split at h
  · simp only [Option.some.injEq] at h
    rw [←h,md5_hex_bytes_length,sha256_digest_bytes_length]
  · contradiction

end CryptoQUBO
