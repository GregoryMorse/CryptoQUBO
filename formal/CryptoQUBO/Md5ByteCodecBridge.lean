module
public import CryptoQUBO.Md5SourcePadding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem md5_nat_four_byte_reconstruction (n : Nat) :
    n%256+256*(n/256%256)+65536*(n/65536%256)+16777216*(n/16777216%256)=n%4294967296 := by
  omega

theorem md5_word_bytes_decode (word : Md5Word) :
    md5LittleEndianWord (md5WordBytes word) 0=word := by
  apply BitVec.eq_of_toNat_eq
  simp [md5LittleEndianWord,md5WordBytes,List.ofFn_succ,List.getD,
    Nat.shiftRight_eq_div_pow,BitVec.toNat_ofNat]
  have h := word.isLt
  omega

def md5NatFromBytes (bytes : List Md5Byte) : Nat :=
  match bytes with
  | [] => 0
  | b::bytes => b.toNat+256*md5NatFromBytes bytes

theorem md5_word_bytes_nat_decode (word : Md5Word) :
    md5NatFromBytes (md5WordBytes word)=word.toNat := by
  simp [md5NatFromBytes,md5WordBytes,List.ofFn_succ,
    Nat.shiftRight_eq_div_pow,BitVec.toNat_ofNat]
  have h := word.isLt
  omega

theorem md5_length_bytes_decode (bits : Nat) :
    md5NatFromBytes (md5LengthBytes bits)=bits%2^64 := by
  simp [md5NatFromBytes,md5LengthBytes,List.ofFn_succ,
    Nat.shiftRight_eq_div_pow,BitVec.toNat_ofNat]
  omega

theorem md5_word_bytes_injective (a b : Md5Word) : md5WordBytes a=md5WordBytes b ↔ a=b := by
  constructor
  · intro h
    have he := congrArg (fun bytes => md5LittleEndianWord bytes 0) h
    simpa only [md5_word_bytes_decode] using he
  · intro h;rw [h]

def md5HexDigit (digit : Fin 16) : Char :=
  ['0','1','2','3','4','5','6','7','8','9','a','b','c','d','e','f'].getD digit.val '0'

def md5ParseHexDigit (digit : Char) : Option (Fin 16) :=
  match digit with
  | '0' => some 0 | '1' => some 1 | '2' => some 2 | '3' => some 3
  | '4' => some 4 | '5' => some 5 | '6' => some 6 | '7' => some 7
  | '8' => some 8 | '9' => some 9 | 'a' => some 10 | 'b' => some 11
  | 'c' => some 12 | 'd' => some 13 | 'e' => some 14 | 'f' => some 15
  | _ => none

theorem md5_hex_digit_inverse : ∀ digit : Fin 16, md5ParseHexDigit (md5HexDigit digit)=some digit := by
  decide +kernel

def md5HexHigh (byte : Md5Byte) : Fin 16 := ⟨byte.toNat/16,by have h:=byte.isLt;omega⟩
def md5HexLow (byte : Md5Byte) : Fin 16 := ⟨byte.toNat%16,Nat.mod_lt _ (by decide)⟩

def md5HexBytes : List Md5Byte → List Char
  | [] => []
  | byte::bytes => md5HexDigit (md5HexHigh byte)::md5HexDigit (md5HexLow byte)::md5HexBytes bytes

def md5ParseHexBytes : List Char → Option (List Md5Byte)
  | [] => some []
  | [_] => none
  | hi::lo::chars => do
    let high ← md5ParseHexDigit hi
    let low ← md5ParseHexDigit lo
    let bytes ← md5ParseHexBytes chars
    pure (BitVec.ofNat 8 (16*high.val+low.val)::bytes)

theorem md5_hex_byte_reconstruction (byte : Md5Byte) :
    BitVec.ofNat 8 (16*(md5HexHigh byte).val+(md5HexLow byte).val)=byte := by
  apply BitVec.eq_of_toNat_eq
  simp only [md5HexHigh,md5HexLow,BitVec.toNat_ofNat]
  have h := byte.isLt
  omega

theorem md5_hex_bytes_inverse (bytes : List Md5Byte) :
    md5ParseHexBytes (md5HexBytes bytes)=some bytes := by
  induction bytes with
  | nil => rfl
  | cons byte bytes ih =>
    simp only [md5HexBytes,md5ParseHexBytes,md5_hex_digit_inverse,ih,
      Option.bind_some,Option.pure_def,md5_hex_byte_reconstruction,Bind.bind,Option.bind]

theorem md5_hex_bytes_length (bytes : List Md5Byte) : (md5HexBytes bytes).length=2*bytes.length := by
  induction bytes with
  | nil => rfl
  | cons byte bytes ih =>
    simp only [md5HexBytes,List.length_cons,ih]
    omega

theorem md5_hex_bytes_injective (a b : List Md5Byte) : md5HexBytes a=md5HexBytes b ↔ a=b := by
  constructor
  · intro h
    have he := congrArg md5ParseHexBytes h
    simpa only [md5_hex_bytes_inverse,Option.some.injEq] using he
  · intro h;rw [h]

def md5RFCByteDigest (message : List Md5Byte) : List Char :=
  md5HexBytes (md5DigestBytes (md5RFCBytesState message))

def md5PythonByteDigest (message : List Md5Byte) : Option (List Char) :=
  (md5PythonBytesState message).map (fun state => md5HexBytes (md5DigestBytes state))

theorem md5_python_byte_digest (message : List Md5Byte) :
    md5PythonByteDigest message =
      if message.length*8<2^64 then some (md5RFCByteDigest message) else none := by
  rw [md5PythonByteDigest,md5_python_all_bytes]
  split <;> simp only [Option.map_some,Option.map_none,md5RFCByteDigest]

theorem md5_rfc_byte_digest_length (message : List Md5Byte) : (md5RFCByteDigest message).length=32 := by
  simp only [md5RFCByteDigest,md5_hex_bytes_length,md5_digest_bytes_length]

end CryptoQUBO
