module
public import CryptoQUBO.AesGenericCipherQuboFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesKeyTraceWordSlot (size : AesKeySize) (i : Fin (aesExpandedWordCount size*32)) :
    Fin (aesExpandedWordCount size) :=
  ⟨i.val/32,by have h := i.isLt; omega⟩

def aesKeyTraceWordBit (size : AesKeySize) (i : Fin (aesExpandedWordCount size*32)) : Fin 32 :=
  ⟨i.val%32,Nat.mod_lt _ (by decide)⟩

theorem aes_key_trace_word_slot_index (size : AesKeySize)
    (word : Fin (aesExpandedWordCount size)) (bit : Fin 32) :
    aesKeyTraceWordSlot size (aesKeyTraceIndex size word.val word.isLt bit)=word := by
  apply Fin.ext
  simp only [aesKeyTraceWordSlot,aesKeyTraceIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_key_trace_word_bit_index (size : AesKeySize)
    (word : Fin (aesExpandedWordCount size)) (bit : Fin 32) :
    aesKeyTraceWordBit size (aesKeyTraceIndex size word.val word.isLt bit)=bit := by
  apply Fin.ext
  simp only [aesKeyTraceWordBit,aesKeyTraceIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_key_trace_word_index_coordinates (size : AesKeySize)
    (i : Fin (aesExpandedWordCount size*32)) :
    aesKeyTraceIndex size (aesKeyTraceWordSlot size i).val (aesKeyTraceWordSlot size i).isLt
      (aesKeyTraceWordBit size i)=i := by
  apply Fin.ext
  simp only [aesKeyTraceWordSlot,aesKeyTraceWordBit,aesKeyTraceIndex,Fin.val_mk]
  omega

def aesKeyTracePack (size : AesKeySize) (words : Fin (aesExpandedWordCount size) → Assignment 32) :
    Assignment (aesExpandedWordCount size*32) :=
  fun i => words (aesKeyTraceWordSlot size i) (aesKeyTraceWordBit size i)

theorem aes_key_trace_word_pack (size : AesKeySize)
    (words : Fin (aesExpandedWordCount size) → Assignment 32) (word : Fin (aesExpandedWordCount size)) :
    aesKeyTraceWord size (aesKeyTracePack size words) word.val=words word := by
  funext bit
  rw [aes_key_trace_word_at size _ word.val word.isLt]
  simp only [aesKeyTracePack,aes_key_trace_word_slot_index,aes_key_trace_word_bit_index]

theorem aes_key_trace_pack_words (size : AesKeySize) (bits : Assignment (aesExpandedWordCount size*32)) :
    aesKeyTracePack size (fun word => aesKeyTraceWord size bits word.val)=bits := by
  funext i
  simp only [aesKeyTracePack]
  rw [aes_key_trace_word_at size bits _ (aesKeyTraceWordSlot size i).isLt,
    aes_key_trace_word_index_coordinates]

def aesCipherStateSlot (size : AesKeySize) (i : Fin (aesCipherStateCount size*128)) :
    Fin (aesCipherStateCount size) :=
  ⟨i.val/128,by have h := i.isLt; omega⟩

def aesCipherStateBit (size : AesKeySize) (i : Fin (aesCipherStateCount size*128)) : Fin 128 :=
  ⟨i.val%128,Nat.mod_lt _ (by decide)⟩

theorem aes_cipher_state_slot_index (size : AesKeySize)
    (slot : Fin (aesCipherStateCount size)) (bit : Fin 128) :
    aesCipherStateSlot size (aesCipherStateIndex size slot bit)=slot := by
  apply Fin.ext
  simp only [aesCipherStateSlot,aesCipherStateIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_cipher_state_bit_index (size : AesKeySize)
    (slot : Fin (aesCipherStateCount size)) (bit : Fin 128) :
    aesCipherStateBit size (aesCipherStateIndex size slot bit)=bit := by
  apply Fin.ext
  simp only [aesCipherStateBit,aesCipherStateIndex,Fin.val_mk]
  have hb := bit.isLt
  omega

theorem aes_cipher_state_index_coordinates (size : AesKeySize)
    (i : Fin (aesCipherStateCount size*128)) :
    aesCipherStateIndex size (aesCipherStateSlot size i) (aesCipherStateBit size i)=i := by
  apply Fin.ext
  simp only [aesCipherStateSlot,aesCipherStateBit,aesCipherStateIndex,Fin.val_mk]
  omega

def aesCipherStatePack (size : AesKeySize)
    (states : Fin (aesCipherStateCount size) → Assignment 128) :
    Assignment (aesCipherStateCount size*128) :=
  fun i => states (aesCipherStateSlot size i) (aesCipherStateBit size i)

def aesCipherLogicalPack (size : AesKeySize) (keys : Assignment (aesExpandedWordCount size*32))
    (states : Fin (aesCipherStateCount size) → Assignment 128) :
    Assignment (aesCipherLogicalCount size) :=
  joinAssignment keys (aesCipherStatePack size states)

theorem aes_cipher_key_bits_logical_pack (size : AesKeySize)
    (keys : Assignment (aesExpandedWordCount size*32))
    (states : Fin (aesCipherStateCount size) → Assignment 128) :
    aesCipherKeyBits size (aesCipherLogicalPack size keys states)=keys := by
  funext i
  exact joinAssignment_input keys (aesCipherStatePack size states) i

theorem aes_cipher_state_slice_logical_pack (size : AesKeySize)
    (keys : Assignment (aesExpandedWordCount size*32))
    (states : Fin (aesCipherStateCount size) → Assignment 128) (slot : Fin (aesCipherStateCount size)) :
    aesCipherStateSlice size (aesCipherLogicalPack size keys states) slot=states slot := by
  funext bit
  change joinAssignment keys (aesCipherStatePack size states)
    (auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesCipherStateIndex size slot bit))=_
  rw [joinAssignment_aux]
  simp only [aesCipherStatePack,aes_cipher_state_slot_index,aes_cipher_state_bit_index]

theorem aes_cipher_logical_pack_slices (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    aesCipherLogicalPack size (aesCipherKeyBits size v) (aesCipherStateSlice size v)=v := by
  have hp : aesCipherStatePack size (aesCipherStateSlice size v)=
      (fun i => v (auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128) i)) := by
    funext i
    simp only [aesCipherStatePack,aesCipherStateSlice,aes_cipher_state_index_coordinates]
  rw [aesCipherLogicalPack,hp]
  exact join_assignment_split _ _ v

end CryptoQUBO
