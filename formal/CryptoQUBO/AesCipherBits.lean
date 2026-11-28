module
public import CryptoQUBO.AesCipherConstraints
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_msb_reverse_lsb (a : AesByte) :
    aesMsbReverse (aesLsbAssignment a)=aesMsbAssignment a := by
  rfl

theorem aes_lsb_reverse_msb (a : AesByte) :
    aesLsbAssignment a=aesMsbReverse (aesMsbAssignment a) := by
  have h := congrArg aesMsbReverse (aes_msb_reverse_lsb a)
  simpa only [aes_msb_reverse_involution] using h

def aesLsbByte (bits : Assignment 8) : AesByte :=
  aesMsbByte (aesMsbReverse bits)

theorem aes_lsb_byte_assignment (a : AesByte) :
    aesLsbByte (aesLsbAssignment a)=a := by
  rw [aesLsbByte,aes_msb_reverse_lsb,aes_msb_byte_assignment]

theorem aes_lsb_assignment_byte (bits : Assignment 8) :
    aesLsbAssignment (aesLsbByte bits)=bits := by
  rw [aes_lsb_reverse_msb,aesLsbByte,aes_msb_assignment_byte,aes_msb_reverse_involution]

def aesRectBitIndex {n : Nat} (column : Fin n) (row : Fin 4) (bit : Fin 8) :
    Fin (32*n) :=
  ⟨32*column.val+8*row.val+bit.val,by
    have hc := column.isLt
    have hr := row.isLt
    have hb := bit.isLt
    omega⟩

def aesRectColumn {n : Nat} (i : Fin (32*n)) : Fin n :=
  ⟨i.val/32,by have hi := i.isLt; omega⟩

def aesRectRow {n : Nat} (i : Fin (32*n)) : Fin 4 :=
  ⟨(i.val%32)/8,by have hm := Nat.mod_lt i.val (by decide : 0<32); omega⟩

def aesRectBit {n : Nat} (i : Fin (32*n)) : Fin 8 :=
  ⟨i.val%8,Nat.mod_lt _ (by decide)⟩

theorem aes_rect_column_index {n : Nat} (column : Fin n) (row : Fin 4) (bit : Fin 8) :
    aesRectColumn (aesRectBitIndex column row bit)=column := by
  apply Fin.ext
  simp only [aesRectColumn,aesRectBitIndex,Fin.val_mk]
  have hr := row.isLt
  have hb := bit.isLt
  omega

theorem aes_rect_row_index {n : Nat} (column : Fin n) (row : Fin 4) (bit : Fin 8) :
    aesRectRow (aesRectBitIndex column row bit)=row := by
  apply Fin.ext
  simp only [aesRectRow,aesRectBitIndex,Fin.val_mk]
  have hr := row.isLt
  have hb := bit.isLt
  omega

theorem aes_rect_bit_index {n : Nat} (column : Fin n) (row : Fin 4) (bit : Fin 8) :
    aesRectBit (aesRectBitIndex column row bit)=bit := by
  apply Fin.ext
  simp only [aesRectBit,aesRectBitIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_rect_index_coordinates {n : Nat} (i : Fin (32*n)) :
    aesRectBitIndex (aesRectColumn i) (aesRectRow i) (aesRectBit i)=i := by
  apply Fin.ext
  simp only [aesRectBitIndex,aesRectColumn,aesRectRow,aesRectBit,Fin.val_mk]
  omega

def aesRectLsbAssignment {n : Nat} (bytes : Fin n → AesWord) : Assignment (32*n) :=
  fun i => aesLsbAssignment (bytes (aesRectColumn i) (aesRectRow i)) (aesRectBit i)

def aesRectLsbDecode {n : Nat} (bits : Assignment (32*n)) : Fin n → AesWord :=
  fun column row => aesLsbByte (fun bit => bits (aesRectBitIndex column row bit))

theorem aes_rect_lsb_at {n : Nat} (bytes : Fin n → AesWord)
    (column : Fin n) (row : Fin 4) (bit : Fin 8) :
    aesRectLsbAssignment bytes (aesRectBitIndex column row bit)=
      aesLsbAssignment (bytes column row) bit := by
  simp only [aesRectLsbAssignment,aes_rect_column_index,aes_rect_row_index,aes_rect_bit_index]

theorem aes_rect_decode_assignment {n : Nat} (bytes : Fin n → AesWord) :
    aesRectLsbDecode (aesRectLsbAssignment bytes)=bytes := by
  funext column row
  unfold aesRectLsbDecode
  have h : (fun bit => aesRectLsbAssignment bytes (aesRectBitIndex column row bit)) =
      aesLsbAssignment (bytes column row) := by
    funext bit
    exact aes_rect_lsb_at bytes column row bit
  rw [h,aes_lsb_byte_assignment]

theorem aes_rect_assignment_decode {n : Nat} (bits : Assignment (32*n)) :
    aesRectLsbAssignment (aesRectLsbDecode bits)=bits := by
  funext i
  unfold aesRectLsbAssignment aesRectLsbDecode
  rw [aes_lsb_assignment_byte,aes_rect_index_coordinates]

theorem aes_rect_assignment_injective (n : Nat) :
    Function.Injective (@aesRectLsbAssignment n) := by
  intro a b h
  have hd := congrArg aesRectLsbDecode h
  simpa only [aes_rect_decode_assignment] using hd

theorem aes_rect_decode_injective (n : Nat) :
    Function.Injective (@aesRectLsbDecode n) := by
  intro a b h
  have he := congrArg aesRectLsbAssignment h
  simpa only [aes_rect_assignment_decode] using he

theorem aes_rect_assignment_bijective (n : Nat) :
    Function.Injective (@aesRectLsbAssignment n) ∧
      (∀ bits : Assignment (32*n), ∃ bytes : Fin n → AesWord, aesRectLsbAssignment bytes=bits) :=
  ⟨aes_rect_assignment_injective n,fun bits => ⟨aesRectLsbDecode bits,
    aes_rect_assignment_decode bits⟩⟩

theorem aes_rect_decode_bijective (n : Nat) :
    Function.Injective (@aesRectLsbDecode n) ∧
      (∀ bytes : Fin n → AesWord, ∃ bits : Assignment (32*n), aesRectLsbDecode bits=bytes) :=
  ⟨aes_rect_decode_injective n,fun bytes => ⟨aesRectLsbAssignment bytes,
    aes_rect_decode_assignment bytes⟩⟩

def aesEncryptLsbReference (size : AesKeySize) (key : Assignment (32*aesKeyWords size))
    (input : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesEncryptReference size (aesRectLsbDecode key) (aesRectLsbDecode input))

def aesDecryptLsbReference (size : AesKeySize) (key : Assignment (32*aesKeyWords size))
    (input : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesDecryptReference size (aesRectLsbDecode key) (aesRectLsbDecode input))

theorem aes_decrypt_encrypt_lsb_reference (size : AesKeySize)
    (key : Assignment (32*aesKeyWords size)) (input : Assignment 128) :
    aesDecryptLsbReference size key (aesEncryptLsbReference size key input)=input := by
  rw [aesDecryptLsbReference,aesEncryptLsbReference,aes_rect_decode_assignment,
    aes_decrypt_encrypt_reference,aes_rect_assignment_decode]

theorem aes_encrypt_decrypt_lsb_reference (size : AesKeySize)
    (key : Assignment (32*aesKeyWords size)) (input : Assignment 128) :
    aesEncryptLsbReference size key (aesDecryptLsbReference size key input)=input := by
  rw [aesEncryptLsbReference,aesDecryptLsbReference,aes_rect_decode_assignment,
    aes_encrypt_decrypt_reference,aes_rect_assignment_decode]

theorem aes_constraints_iff_encrypt_lsb_reference (size : AesKeySize)
    (key : Assignment (32*aesKeyWords size)) (input output : Assignment 128) :
    (∃ words trace, AesEncryptionConstraints size (aesRectLsbDecode key)
      (aesRectLsbDecode input) (aesRectLsbDecode output) words trace) ↔
        output=aesEncryptLsbReference size key input := by
  rw [aes_encryption_constraints_iff_reference]
  constructor
  · intro h
    have he := congrArg aesRectLsbAssignment h
    simpa only [aes_rect_assignment_decode,aesEncryptLsbReference] using he
  · intro h
    have hd := congrArg (@aesRectLsbDecode 4) h
    simpa only [aesEncryptLsbReference,aes_rect_decode_assignment] using hd

theorem aes_constraints_iff_decrypt_lsb_reference (size : AesKeySize)
    (key : Assignment (32*aesKeyWords size)) (input output : Assignment 128) :
    (∃ words trace, AesEncryptionConstraints size (aesRectLsbDecode key)
      (aesRectLsbDecode input) (aesRectLsbDecode output) words trace) ↔
        aesDecryptLsbReference size key output=input := by
  rw [aes_constraints_iff_encrypt_lsb_reference]
  constructor
  · intro h
    rw [h,aes_decrypt_encrypt_lsb_reference]
  · intro h
    have he := congrArg (aesEncryptLsbReference size key) h
    simpa only [aes_encrypt_decrypt_lsb_reference] using he

end CryptoQUBO
