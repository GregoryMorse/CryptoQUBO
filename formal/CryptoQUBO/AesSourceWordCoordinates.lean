module
public import CryptoQUBO.AesCipherBits
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSourceByteReverse (r : Fin 4) : Fin 4 :=
  ⟨3-r.val,by have h := r.isLt; omega⟩

theorem aes_source_byte_reverse_involution (r : Fin 4) :
    aesSourceByteReverse (aesSourceByteReverse r)=r := by
  apply Fin.ext
  simp only [aesSourceByteReverse,Fin.val_mk]
  have h := r.isLt
  omega

def aesSourceStoredIndex (slot : Fin 4) (bit : Fin 8) : Fin 32 :=
  ⟨8*slot.val+bit.val,by
    have hs := slot.isLt
    have hb := bit.isLt
    omega⟩

def aesSourceStoredSlot (i : Fin 32) : Fin 4 :=
  ⟨i.val/8,by have hi := i.isLt; omega⟩

def aesSourceStoredBit (i : Fin 32) : Fin 8 :=
  ⟨i.val%8,Nat.mod_lt _ (by decide)⟩

theorem aes_source_stored_slot_index (slot : Fin 4) (bit : Fin 8) :
    aesSourceStoredSlot (aesSourceStoredIndex slot bit)=slot := by
  apply Fin.ext
  simp only [aesSourceStoredSlot,aesSourceStoredIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_source_stored_bit_index (slot : Fin 4) (bit : Fin 8) :
    aesSourceStoredBit (aesSourceStoredIndex slot bit)=bit := by
  apply Fin.ext
  simp only [aesSourceStoredBit,aesSourceStoredIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_source_stored_index_coordinates (i : Fin 32) :
    aesSourceStoredIndex (aesSourceStoredSlot i) (aesSourceStoredBit i)=i := by
  apply Fin.ext
  simp only [aesSourceStoredIndex,aesSourceStoredSlot,aesSourceStoredBit,Fin.val_mk]
  omega

def aesSourceReverseIndex (i : Fin 32) : Fin 32 :=
  aesSourceStoredIndex (aesSourceByteReverse (aesSourceStoredSlot i))
    (aesSourceStoredBit i)

theorem aes_source_reverse_index_involution (i : Fin 32) :
    aesSourceReverseIndex (aesSourceReverseIndex i)=i := by
  simp only [aesSourceReverseIndex,aes_source_stored_slot_index,
    aes_source_stored_bit_index,aes_source_byte_reverse_involution,
    aes_source_stored_index_coordinates]

def aesSourceReverseIndexExpression (i : Fin 32) : Nat :=
  8*((31-i.val)/8)+7-(31-i.val)%8

theorem aes_source_reverse_index_expression :
    ∀ i : Fin 32, (aesSourceReverseIndex i).val=aesSourceReverseIndexExpression i := by
  decide +kernel

def aesSourceReverseIndexTable (i : Fin 32) : Nat :=
  match i.val with
  | 0 => 24 | 1 => 25 | 2 => 26 | 3 => 27 | 4 => 28 | 5 => 29 | 6 => 30 | 7 => 31
  | 8 => 16 | 9 => 17 | 10 => 18 | 11 => 19 | 12 => 20 | 13 => 21 | 14 => 22 | 15 => 23
  | 16 => 8 | 17 => 9 | 18 => 10 | 19 => 11 | 20 => 12 | 21 => 13 | 22 => 14 | 23 => 15
  | 24 => 0 | 25 => 1 | 26 => 2 | 27 => 3 | 28 => 4 | 29 => 5 | 30 => 6 | _ => 7

theorem aes_source_reverse_index_table :
    ∀ i : Fin 32, (aesSourceReverseIndex i).val=aesSourceReverseIndexTable i := by
  decide +kernel

def aesSourceReverseWordBits (bits : Assignment 32) : Assignment 32 :=
  fun i => bits (aesSourceReverseIndex i)

theorem aes_source_reverse_word_bits_involution (bits : Assignment 32) :
    aesSourceReverseWordBits (aesSourceReverseWordBits bits)=bits := by
  funext i
  simp only [aesSourceReverseWordBits,aes_source_reverse_index_involution]

def aesSourceWordAssignment (word : AesWord) : Assignment 32 :=
  fun i => aesLsbAssignment (word (aesSourceByteReverse (aesSourceStoredSlot i)))
    (aesSourceStoredBit i)

def aesSourceStoredByte (bits : Assignment 32) (slot : Fin 4) : AesByte :=
  aesLsbByte (fun bit => bits (aesSourceStoredIndex slot bit))

def aesSourceWordDecode (bits : Assignment 32) : AesWord :=
  fun row => aesSourceStoredByte bits (aesSourceByteReverse row)

theorem aes_source_stored_byte_assignment (word : AesWord) (slot : Fin 4) :
    aesSourceStoredByte (aesSourceWordAssignment word) slot=
      word (aesSourceByteReverse slot) := by
  unfold aesSourceStoredByte
  have h : (fun bit => aesSourceWordAssignment word (aesSourceStoredIndex slot bit))=
      aesLsbAssignment (word (aesSourceByteReverse slot)) := by
    funext bit
    simp only [aesSourceWordAssignment,aes_source_stored_slot_index,
      aes_source_stored_bit_index]
  rw [h,aes_lsb_byte_assignment]

theorem aes_source_word_decode_assignment (word : AesWord) :
    aesSourceWordDecode (aesSourceWordAssignment word)=word := by
  funext row
  simp only [aesSourceWordDecode,aes_source_stored_byte_assignment,
    aes_source_byte_reverse_involution]

theorem aes_source_word_assignment_decode (bits : Assignment 32) :
    aesSourceWordAssignment (aesSourceWordDecode bits)=bits := by
  funext i
  unfold aesSourceWordAssignment aesSourceWordDecode
  rw [aes_source_byte_reverse_involution]
  unfold aesSourceStoredByte
  rw [aes_lsb_assignment_byte,aes_source_stored_index_coordinates]

theorem aes_source_word_assignment_injective :
    Function.Injective aesSourceWordAssignment := by
  intro a b h
  have hd := congrArg aesSourceWordDecode h
  simpa only [aes_source_word_decode_assignment] using hd

theorem aes_source_word_decode_injective :
    Function.Injective aesSourceWordDecode := by
  intro a b h
  have he := congrArg aesSourceWordAssignment h
  simpa only [aes_source_word_assignment_decode] using he

theorem aes_source_initial_word_layout (word : AesWord) :
    aesSourceReverseWordBits (aesRectLsbAssignment (fun _ : Fin 1 => word))=
      aesSourceWordAssignment word := by
  funext i
  unfold aesSourceReverseWordBits aesRectLsbAssignment aesSourceWordAssignment
  have hr : aesRectRow (n:=1) (aesSourceReverseIndex i)=
      aesSourceByteReverse (aesSourceStoredSlot i) := by
    apply Fin.ext
    simp only [aesRectRow,aesSourceReverseIndex,aesSourceStoredIndex,
      aesSourceByteReverse,aesSourceStoredSlot,aesSourceStoredBit,Fin.val_mk]
    have hi := i.isLt
    omega
  have hb : aesRectBit (n:=1) (aesSourceReverseIndex i)=aesSourceStoredBit i := by
    apply Fin.ext
    simp only [aesRectBit,aesSourceReverseIndex,aesSourceStoredIndex,
      aesSourceByteReverse,aesSourceStoredSlot,aesSourceStoredBit,Fin.val_mk]
    omega
  rw [hr,hb]

def aesSourceWordXor (a b : Assignment 32) : Assignment 32 :=
  fun i => Bool.xor (a i) (b i)

theorem aes_source_word_xor_assignment (a b : AesWord) :
    aesSourceWordXor (aesSourceWordAssignment a) (aesSourceWordAssignment b)=
      aesSourceWordAssignment (aesWordXor a b) := by
  funext i
  exact (aes_lsb_assignment_xor (a (aesSourceByteReverse (aesSourceStoredSlot i)))
    (b (aesSourceByteReverse (aesSourceStoredSlot i))) (aesSourceStoredBit i)).symm

def aesSourceSubWord (bits : Assignment 32) : Assignment 32 :=
  fun i => aesLsbAssignment
    (aesReferenceSbox (aesSourceStoredByte bits (aesSourceStoredSlot i)))
      (aesSourceStoredBit i)

theorem aes_source_sub_word_assignment (word : AesWord) :
    aesSourceSubWord (aesSourceWordAssignment word)=
      aesSourceWordAssignment (aesSubWordReference word) := by
  funext i
  simp only [aesSourceSubWord,aes_source_stored_byte_assignment,
    aesSourceWordAssignment,aesSubWordReference]

def aesSourceRotSubSlot (slot : Fin 4) : Fin 4 :=
  ⟨(slot.val+3)%4,Nat.mod_lt _ (by decide)⟩

theorem aes_source_rot_sub_slot (slot : Fin 4) :
    aesSourceByteReverse (aesSourceRotSubSlot slot)=
      ⟨((aesSourceByteReverse slot).val+1)%4,Nat.mod_lt _ (by decide)⟩ := by
  revert slot
  decide +kernel

def aesSourceRotSubWord (bits : Assignment 32) : Assignment 32 :=
  fun i => aesLsbAssignment
    (aesReferenceSbox (aesSourceStoredByte bits
      (aesSourceRotSubSlot (aesSourceStoredSlot i)))) (aesSourceStoredBit i)

theorem aes_source_rot_sub_word_assignment (word : AesWord) :
    aesSourceRotSubWord (aesSourceWordAssignment word)=
      aesSourceWordAssignment (aesSubWordReference (aesRotWordReference word)) := by
  funext i
  simp only [aesSourceRotSubWord,aes_source_stored_byte_assignment,
    aes_source_rot_sub_slot,aesSourceWordAssignment,
    aesSubWordReference,aesRotWordReference]

def aesSourceRoundConstantBits (j : Fin 10) : Assignment 32 :=
  fun i => (match j.val with
    | 0 => 16777216 | 1 => 33554432 | 2 => 67108864 | 3 => 134217728
    | 4 => 268435456 | 5 => 536870912 | 6 => 1073741824 | 7 => 2147483648
    | 8 => 452984832 | _ => 905969664 : Nat).testBit i.val

theorem aes_source_round_constant_bits :
    ∀ (j : Fin 10) (i : Fin 32),
      aesSourceRoundConstantBits j i=
        aesSourceWordAssignment (aesRoundConstantWord (j.val+1)) i := by
  decide +kernel

end CryptoQUBO
