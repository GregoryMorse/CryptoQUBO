module
public import CryptoQUBO.ShaPythonIntegerBridge
public import CryptoQUBO.Md5ByteCodecBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO
abbrev ShaByte := BitVec 8

def shaBigEndianWordBytes (word : ShaWord) : List ShaByte := (md5WordBytes word).reverse
def shaBigEndianLengthBytes (bits : Nat) : List ShaByte := (md5LengthBytes bits).reverse
def shaBigEndianNat (bytes : List ShaByte) : Nat := md5NatFromBytes bytes.reverse

theorem sha_big_endian_word_bytes_length (word : ShaWord) : (shaBigEndianWordBytes word).length=4 := by
  simp only [shaBigEndianWordBytes,List.length_reverse,md5_word_bytes_length]
theorem sha_big_endian_length_bytes_length (bits : Nat) : (shaBigEndianLengthBytes bits).length=8 := by
  simp only [shaBigEndianLengthBytes,List.length_reverse,md5_length_bytes_length]
theorem sha_big_endian_word_decode (word : ShaWord) : shaBigEndianNat (shaBigEndianWordBytes word)=word.toNat := by
  simp only [shaBigEndianNat,shaBigEndianWordBytes,List.reverse_reverse,md5_word_bytes_nat_decode]
theorem sha_big_endian_length_decode (bits : Nat) : shaBigEndianNat (shaBigEndianLengthBytes bits)=bits%2^64 := by
  simp only [shaBigEndianNat,shaBigEndianLengthBytes,List.reverse_reverse,md5_length_bytes_decode]
theorem sha_big_endian_length_decode_in_range (bits : Nat) (h : bits<2^64) :
    shaBigEndianNat (shaBigEndianLengthBytes bits)=bits := by
  rw [sha_big_endian_length_decode,Nat.mod_eq_of_lt h]
theorem sha_big_endian_word_injective (a b : ShaWord) : shaBigEndianWordBytes a=shaBigEndianWordBytes b ↔ a=b := by
  simp only [shaBigEndianWordBytes,List.reverse_inj,md5_word_bytes_injective]

/-- Source big-endian complete four-byte slice decoder; defaults only totalize out-of-bounds indices. -/
def shaBigEndianWord (bytes : List ShaByte) (offset : Nat) : ShaWord :=
  BitVec.ofNat 32 (16777216*(bytes.getD offset 0).toNat+
    65536*(bytes.getD (offset+1) 0).toNat+256*(bytes.getD (offset+2) 0).toNat+
    (bytes.getD (offset+3) 0).toNat)

theorem sha_big_endian_word_roundtrip (word : ShaWord) :
    shaBigEndianWord (shaBigEndianWordBytes word) 0=word := by
  apply BitVec.eq_of_toNat_eq
  simp [shaBigEndianWord,shaBigEndianWordBytes,md5WordBytes,List.ofFn_succ,List.getD,
    Nat.shiftRight_eq_div_pow,BitVec.toNat_ofNat]
  have h := word.isLt
  omega

def shaByteBlocks (bytes : List ShaByte) : List ShaBlock :=
  List.ofFn (fun chunk : Fin (bytes.length/64) =>
    fun word : Fin 16 => shaBigEndianWord bytes (64*chunk.val+4*word.val))
theorem sha_byte_blocks_length (bytes : List ShaByte) : (shaByteBlocks bytes).length=bytes.length/64 := by
  simp only [shaByteBlocks,List.length_ofFn]
theorem sha_byte_block_word_bounds (bytes : List ShaByte)
    (chunk : Fin (bytes.length/64)) (word : Fin 16) (byte : Fin 4) :
    64*chunk.val+4*word.val+byte.val<bytes.length := by
  exact md5_byte_block_word_in_bounds bytes chunk word byte

/-- Source state immediately before the possibly failing length to_bytes call. -/
def shaPythonPaddingPrefix (message : List ShaByte) : List ShaByte :=
  message ++ [BitVec.ofNat 8 128] ++ List.replicate (md5PythonZeroByteCount message.length) 0
def shaFipsBytePadding (message : List ShaByte) : List ShaByte :=
  message ++ [BitVec.ofNat 8 128] ++ List.replicate (md5ZeroByteCount message.length) 0 ++
    shaBigEndianLengthBytes (message.length*8)
def shaPythonBytePadding (message : List ShaByte) : Option (List ShaByte) :=
  if message.length*8<2^64 then
    some (shaPythonPaddingPrefix message ++ shaBigEndianLengthBytes (message.length*8))
  else none

/-- Mutation is observable even when the length serializer fails. -/
def shaPythonPaddingOutcome (message : List ShaByte) : List ShaByte × Option (List ShaByte) :=
  if message.length*8<2^64 then
    (shaPythonPaddingPrefix message ++ shaBigEndianLengthBytes (message.length*8),shaPythonBytePadding message)
  else (shaPythonPaddingPrefix message,none)

/-- Finite operational model of the source while rem !=0 append-zero loop. -/
def shaAppendZeroLoop : Nat → List ShaByte → List ShaByte
  | 0,bytes => bytes
  | n+1,bytes => shaAppendZeroLoop n (bytes++[0])
theorem sha_append_zero_loop (count : Nat) (bytes : List ShaByte) :
    shaAppendZeroLoop count bytes=bytes++List.replicate count 0 := by
  induction count generalizing bytes with
  | zero => simp only [shaAppendZeroLoop,List.replicate_zero,List.append_nil]
  | succ count ih =>
    simp only [shaAppendZeroLoop,ih,List.replicate_succ,List.append_assoc,List.cons_append,List.nil_append]
def shaPythonPrefixLoop (message : List ShaByte) : List ShaByte :=
  shaAppendZeroLoop (md5PythonZeroByteCount message.length) (message++[BitVec.ofNat 8 128])
theorem sha_python_prefix_loop (message : List ShaByte) : shaPythonPrefixLoop message=shaPythonPaddingPrefix message := by
  rw [shaPythonPrefixLoop,sha_append_zero_loop]
  rfl
def shaPythonLoopOutcome (message : List ShaByte) : List ShaByte × Option (List ShaByte) :=
  let paddedPrefix := shaPythonPrefixLoop message
  if message.length*8<2^64 then
    (paddedPrefix++shaBigEndianLengthBytes (message.length*8),some (paddedPrefix++shaBigEndianLengthBytes (message.length*8)))
  else (paddedPrefix,none)
theorem sha_python_loop_outcome (message : List ShaByte) :
    shaPythonLoopOutcome message=shaPythonPaddingOutcome message := by
  simp only [shaPythonLoopOutcome,sha_python_prefix_loop,shaPythonPaddingOutcome,shaPythonBytePadding]
  split <;> simp_all only [if_pos,if_neg]

theorem sha_python_byte_padding (message : List ShaByte) :
    shaPythonBytePadding message=if message.length*8<2^64 then some (shaFipsBytePadding message) else none := by
  simp only [shaPythonBytePadding,shaPythonPaddingPrefix,shaFipsBytePadding,md5_python_zero_byte_count]
theorem sha_python_padding_success (message : List ShaByte) :
    (∃ padded,shaPythonBytePadding message=some padded) ↔ message.length*8<2^64 := by
  rw [sha_python_byte_padding]
  split <;> simp_all
theorem sha_python_padding_failure_mutation (message : List ShaByte) (h : ¬message.length*8<2^64) :
    shaPythonPaddingOutcome message=(shaPythonPaddingPrefix message,none) := by
  simp only [shaPythonPaddingOutcome,if_neg h]
theorem sha_python_padding_success_mutation (message : List ShaByte) (h : message.length*8<2^64) :
    shaPythonPaddingOutcome message=(shaFipsBytePadding message,some (shaFipsBytePadding message)) := by
  simp only [shaPythonPaddingOutcome,if_pos h,sha_python_byte_padding,shaPythonPaddingPrefix,
    shaFipsBytePadding,md5_python_zero_byte_count]
theorem sha_python_padding_prefix_length (message : List ShaByte) :
    (shaPythonPaddingPrefix message).length=message.length+1+md5ZeroByteCount message.length := by
  simp only [shaPythonPaddingPrefix,List.length_append,List.length_cons,List.length_nil,
    List.length_replicate,md5_python_zero_byte_count]
theorem sha_fips_byte_padding_length (message : List ShaByte) :
    (shaFipsBytePadding message).length=message.length+1+md5ZeroByteCount message.length+8 := by
  simp only [shaFipsBytePadding,List.length_append,List.length_cons,List.length_nil,
    List.length_replicate,sha_big_endian_length_bytes_length]
theorem sha_fips_byte_padding_blocks (message : List ShaByte) : (shaFipsBytePadding message).length%64=0 := by
  rw [sha_fips_byte_padding_length,md5_padded_byte_length_mod]
theorem sha_byte_padding_no_trailing_bytes (message : List ShaByte) :
    (shaByteBlocks (shaFipsBytePadding message)).length*64=(shaFipsBytePadding message).length := by
  rw [sha_byte_blocks_length]
  have h := sha_fips_byte_padding_blocks message
  omega

/-- Every message bit length, including non-byte-aligned, has a full64-bit BE tail. -/
def shaFipsLengthBits (bits : Nat) : List Bool :=
  List.ofFn (fun i : Fin 64 => (BitVec.ofNat 64 bits).getMsbD i.val)
def shaFipsBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false ++ shaFipsLengthBits message.length
def shaFipsBitPaddingInDomain (message : List Bool) : Option (List Bool) :=
  if message.length<2^64 then some (shaFipsBitPadding message) else none

theorem sha_fips_length_bits_length (bits : Nat) : (shaFipsLengthBits bits).length=64 := by
  simp only [shaFipsLengthBits,List.length_ofFn]
theorem sha_fips_bit_padding_length (message : List Bool) :
    (shaFipsBitPadding message).length=message.length+1+md5ZeroBitCount message.length+64 := by
  simp only [shaFipsBitPadding,List.length_append,List.length_cons,List.length_nil,
    List.length_replicate,sha_fips_length_bits_length]
theorem sha_fips_bit_padding_blocks (message : List Bool) : (shaFipsBitPadding message).length%512=0 := by
  rw [sha_fips_bit_padding_length]
  unfold md5ZeroBitCount
  omega
theorem sha_fips_bit_padding_domain (message : List Bool) :
    (∃ padded,shaFipsBitPaddingInDomain message=some padded) ↔ message.length<2^64 := by
  unfold shaFipsBitPaddingInDomain
  split <;> simp_all
theorem sha_byte_bit_padding_count (bytes : Nat) :
    1+md5ZeroBitCount (8*bytes)=8*(1+md5ZeroByteCount bytes) := by
  exact md5_byte_padding_bit_count bytes

def sha1DigestBytes (state : Sha1Registers) : List ShaByte :=
  shaBigEndianWordBytes state.a ++ shaBigEndianWordBytes state.b ++ shaBigEndianWordBytes state.c ++
    shaBigEndianWordBytes state.d ++ shaBigEndianWordBytes state.e
def sha256DigestBytes (state : Sha256Registers) : List ShaByte :=
  shaBigEndianWordBytes state.a ++ shaBigEndianWordBytes state.b ++ shaBigEndianWordBytes state.c ++
    shaBigEndianWordBytes state.d ++ shaBigEndianWordBytes state.e ++ shaBigEndianWordBytes state.f ++
    shaBigEndianWordBytes state.g ++ shaBigEndianWordBytes state.h
theorem sha1_digest_bytes_length (state : Sha1Registers) : (sha1DigestBytes state).length=20 := by
  simp only [sha1DigestBytes,List.length_append,sha_big_endian_word_bytes_length]
theorem sha256_digest_bytes_length (state : Sha256Registers) : (sha256DigestBytes state).length=32 := by
  simp only [sha256DigestBytes,List.length_append,sha_big_endian_word_bytes_length]

def sha1FipsByteDigest (message : List ShaByte) : List Char :=
  md5HexBytes (sha1DigestBytes (sha1FipsBlocks (shaByteBlocks (shaFipsBytePadding message))))
def sha256FipsByteDigest (message : List ShaByte) : List Char :=
  md5HexBytes (sha256DigestBytes (sha256FipsBlocks (shaByteBlocks (shaFipsBytePadding message))))
def sha1PythonByteDigest (message : List ShaByte) : Option (List Char) :=
  (shaPythonBytePadding message).map (fun padded => md5HexBytes
    (sha1DigestBytes ((shaByteBlocks padded).foldl sha1PythonIntegerCompress sha1PythonInitial)))
def sha256PythonByteDigest (message : List ShaByte) : Option (List Char) :=
  (shaPythonBytePadding message).map (fun padded => md5HexBytes
    (sha256DigestBytes ((shaByteBlocks padded).foldl sha256PythonIntegerCompress sha256PythonInitial)))

theorem sha1_python_byte_digest (message : List ShaByte) :
    sha1PythonByteDigest message=if message.length*8<2^64 then some (sha1FipsByteDigest message) else none := by
  rw [sha1PythonByteDigest,sha_python_byte_padding]
  split <;> simp only [Option.map_some,Option.map_none,sha1_python_integer_all_blocks,
    sha1_python_initial_fips,sha1FipsBlocks,sha1FipsByteDigest]
theorem sha256_python_byte_digest (message : List ShaByte) :
    sha256PythonByteDigest message=if message.length*8<2^64 then some (sha256FipsByteDigest message) else none := by
  rw [sha256PythonByteDigest,sha_python_byte_padding]
  split <;> simp only [Option.map_some,Option.map_none,sha256_python_integer_all_blocks,
    sha256_python_initial_fips,sha256FipsBlocks,sha256FipsByteDigest]
theorem sha1_fips_byte_digest_length (message : List ShaByte) : (sha1FipsByteDigest message).length=40 := by
  simp only [sha1FipsByteDigest,md5_hex_bytes_length,sha1_digest_bytes_length]
theorem sha256_fips_byte_digest_length (message : List ShaByte) : (sha256FipsByteDigest message).length=64 := by
  simp only [sha256FipsByteDigest,md5_hex_bytes_length,sha256_digest_bytes_length]

end CryptoQUBO
