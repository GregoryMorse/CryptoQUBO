module
public import CryptoQUBO.Md5SourceProgramBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

abbrev Md5Byte := BitVec 8

/-- RFC byte-aligned padding, with no bound on message length. -/
def md5ZeroByteCount (n : Nat) : Nat := (119-n%64)%64

/-- Python's signed subtraction and nonnegative remainder after appending0x80. -/
def md5PythonZeroByteCount (n : Nat) : Nat :=
  Int.toNat ((56-((n+1 : Nat) : Int))%64)

theorem md5_python_zero_byte_count (n : Nat) :
    md5PythonZeroByteCount n = md5ZeroByteCount n := by
  unfold md5PythonZeroByteCount md5ZeroByteCount
  omega

theorem md5_zero_byte_count_bound (n : Nat) : md5ZeroByteCount n<64 := by
  exact Nat.mod_lt _ (by decide)

theorem md5_padded_byte_length_mod (n : Nat) : (n+1+md5ZeroByteCount n+8)%64=0 := by
  unfold md5ZeroByteCount
  omega

theorem md5_padding_always (n : Nat) : 1≤1+md5ZeroByteCount n ∧ 1+md5ZeroByteCount n≤64 := by
  have h := md5_zero_byte_count_bound n
  omega

/-- The RFC retains the low64 length bits even beyond the source's to_bytes bound. -/
def md5LengthBytes (bits : Nat) : List Md5Byte :=
  List.ofFn (fun i : Fin 8 => BitVec.ofNat 8 ((BitVec.ofNat 64 bits).toNat >>> (8*i.val)))

theorem md5_length_bytes_length (bits : Nat) : (md5LengthBytes bits).length=8 := by
  simp only [md5LengthBytes,List.length_ofFn]

theorem md5_length_bytes_mod (bits : Nat) : md5LengthBytes (bits%2^64)=md5LengthBytes bits := by
  unfold md5LengthBytes
  congr 1
  funext i
  simp only [BitVec.toNat_ofNat,Nat.mod_mod]

def md5RFCBytePadding (message : List Md5Byte) : List Md5Byte :=
  message ++ [BitVec.ofNat 8 128] ++ List.replicate (md5ZeroByteCount message.length) 0 ++
    md5LengthBytes (message.length*8)

def md5PythonBytePadding (message : List Md5Byte) : Option (List Md5Byte) :=
  if message.length*8<2^64 then
    some (message ++ [BitVec.ofNat 8 128] ++
      List.replicate (md5PythonZeroByteCount message.length) 0 ++ md5LengthBytes (message.length*8))
  else none

theorem md5_python_byte_padding (message : List Md5Byte) :
    md5PythonBytePadding message =
      if message.length*8<2^64 then some (md5RFCBytePadding message) else none := by
  simp only [md5PythonBytePadding,md5RFCBytePadding,md5_python_zero_byte_count]

theorem md5_python_byte_padding_success (message : List Md5Byte) :
    (∃ padded, md5PythonBytePadding message=some padded) ↔ message.length*8<2^64 := by
  rw [md5_python_byte_padding]
  split <;> simp_all

theorem md5_rfc_byte_padding_length (message : List Md5Byte) :
    (md5RFCBytePadding message).length=message.length+1+md5ZeroByteCount message.length+8 := by
  simp only [md5RFCBytePadding,List.length_append,List.length_cons,List.length_nil,
    List.length_replicate,md5_length_bytes_length]

theorem md5_rfc_byte_padding_blocks (message : List Md5Byte) :
    (md5RFCBytePadding message).length%64=0 := by
  rw [md5_rfc_byte_padding_length,md5_padded_byte_length_mod]

def md5LittleEndianWord (message : List Md5Byte) (offset : Nat) : Md5Word :=
  BitVec.ofNat 32 ((message.getD offset 0).toNat +
    256*(message.getD (offset+1) 0).toNat +
    65536*(message.getD (offset+2) 0).toNat +
    16777216*(message.getD (offset+3) 0).toNat)

def md5ByteBlocks (message : List Md5Byte) : List Md5Block :=
  List.ofFn (fun chunk : Fin (message.length/64) =>
    fun word : Fin 16 => md5LittleEndianWord message (64*chunk.val+4*word.val))

theorem md5_byte_blocks_length (message : List Md5Byte) :
    (md5ByteBlocks message).length=message.length/64 := by
  simp only [md5ByteBlocks,List.length_ofFn]

def md5RFCBytesState (message : List Md5Byte) : Md5Registers :=
  md5RFCBlocks (md5ByteBlocks (md5RFCBytePadding message))

def md5PythonBytesState (message : List Md5Byte) : Option Md5Registers :=
  (md5PythonBytePadding message).map (fun padded => md5PythonBlocks (md5ByteBlocks padded))

theorem md5_python_all_bytes (message : List Md5Byte) :
    md5PythonBytesState message =
      if message.length*8<2^64 then some (md5RFCBytesState message) else none := by
  rw [md5PythonBytesState,md5_python_byte_padding]
  split <;> simp only [Option.map_some,Option.map_none,md5_python_all_blocks,md5RFCBytesState]

/-- RFC padding for every bit length, including non-byte-aligned messages. -/
def md5ZeroBitCount (n : Nat) : Nat := (959-n%512)%512

def md5RFCBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false

theorem md5_zero_bit_count_bound (n : Nat) : md5ZeroBitCount n<512 := by
  exact Nat.mod_lt _ (by decide)

theorem md5_rfc_bit_padding_length (message : List Bool) :
    (md5RFCBitPadding message).length=message.length+1+md5ZeroBitCount message.length := by
  simp only [md5RFCBitPadding,List.length_append,List.length_cons,List.length_nil,List.length_replicate]

theorem md5_rfc_bit_padding_alignment (message : List Bool) :
    ((md5RFCBitPadding message).length+64)%512=0 := by
  rw [md5_rfc_bit_padding_length]
  unfold md5ZeroBitCount
  omega

theorem md5_rfc_bit_padding_always (n : Nat) :
    1≤1+md5ZeroBitCount n ∧ 1+md5ZeroBitCount n≤512 := by
  have h := md5_zero_bit_count_bound n
  omega

theorem md5_byte_padding_bit_count (n : Nat) :
    1+md5ZeroBitCount (8*n)=8*(1+md5ZeroByteCount n) := by
  unfold md5ZeroBitCount md5ZeroByteCount
  omega

/-- Every four-byte word of each complete block is in bounds. -/
theorem md5_byte_block_word_in_bounds (message : List Md5Byte)
    (chunk : Fin (message.length/64)) (word : Fin 16) (byte : Fin 4) :
    64*chunk.val+4*word.val+byte.val<message.length := by
  have hc := chunk.isLt
  have hw := word.isLt
  have hb := byte.isLt
  omega

theorem md5_byte_blocks_no_trailing_bytes (message : List Md5Byte)
    (h : message.length%64=0) : (md5ByteBlocks message).length*64=message.length := by
  rw [md5_byte_blocks_length]
  omega

def md5WordBytes (word : Md5Word) : List Md5Byte :=
  List.ofFn (fun byte : Fin 4 => BitVec.ofNat 8 (word.toNat >>> (8*byte.val)))

def md5DigestBytes (state : Md5Registers) : List Md5Byte :=
  md5WordBytes state.a ++ md5WordBytes state.b ++ md5WordBytes state.c ++ md5WordBytes state.d

theorem md5_word_bytes_length (word : Md5Word) : (md5WordBytes word).length=4 := by
  simp only [md5WordBytes,List.length_ofFn]

theorem md5_digest_bytes_length (state : Md5Registers) : (md5DigestBytes state).length=16 := by
  simp only [md5DigestBytes,List.length_append,md5_word_bytes_length]

end CryptoQUBO
