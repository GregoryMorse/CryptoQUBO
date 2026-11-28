module
public import CryptoQUBO.AesCipherFlatWires
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_cipher_flat_index_initial_word (size : AesKeySize)
    (word : Fin (aesKeyWords size)) (bit : Fin 32) :
    aesCipherFlatLogicalIndex size (word.val*32+bit.val)=word.val*32+bit.val := by
  have hn := aes_key_words_lt_expanded size
  have hw := word.isLt
  have hb := bit.isLt
  unfold aesCipherFlatLogicalIndex
  repeat (first | omega | split)

theorem aes_cipher_flat_index_generated_word (size : AesKeySize)
    (word : Fin (aesExpandedWordCount size-aesKeyWords size)) (bit : Fin 32) :
    aesCipherFlatLogicalIndex size ((aesKeyWords size+word.val)*32+bit.val)=
      aesCipherExternalCount size+word.val*32+bit.val := by
  have hn := aes_key_words_lt_expanded size
  have hw := word.isLt
  have hb := bit.isLt
  unfold aesCipherFlatLogicalIndex
  repeat (first | omega | split)

theorem aes_cipher_flat_index_plaintext (size : AesKeySize) (bit : Fin 128) :
    aesCipherFlatLogicalIndex size (aesExpandedWordCount size*32+bit.val)=
      aesKeyWords size*32+bit.val := by
  have hb := bit.isLt
  unfold aesCipherFlatLogicalIndex
  repeat (first | omega | split)

theorem aes_cipher_flat_index_ciphertext (size : AesKeySize) (bit : Fin 128) :
    aesCipherFlatLogicalIndex size
      (aesExpandedWordCount size*32+(aesRoundCount size+1)*128+bit.val)=
      aesKeyWords size*32+128+bit.val := by
  have hn := aes_round_count_pos size
  have hb := bit.isLt
  unfold aesCipherFlatLogicalIndex
  repeat (first | omega | split)

theorem aes_cipher_flat_index_intermediate_state (size : AesKeySize)
    (slot : Fin (aesRoundCount size)) (bit : Fin 128) :
    aesCipherFlatLogicalIndex size
      (aesExpandedWordCount size*32+(slot.val+1)*128+bit.val)=
      aesCipherExternalCount size+(aesExpandedWordCount size-aesKeyWords size)*32+
        slot.val*128+bit.val := by
  have hs := slot.isLt
  have hb := bit.isLt
  unfold aesCipherFlatLogicalIndex
  repeat (first | omega | split)

def aesCipherUnflattenLogical (size : AesKeySize)
    (flat : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size)) :
    Assignment (aesCipherLogicalCount size) :=
  fun i => flat (aesCipherFlatLogicalWires size i)

def aesCipherFlattenLogical (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size) :=
  fun i => v (aesCipherUnflatLogicalWires size i)

theorem aes_cipher_unflatten_flatten_logical (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    aesCipherUnflattenLogical size (aesCipherFlattenLogical size v)=v := by
  funext i
  simp only [aesCipherUnflattenLogical,aesCipherFlattenLogical,aes_cipher_unflat_flat_logical_wires]

theorem aes_cipher_flatten_unflatten_logical (size : AesKeySize)
    (v : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size)) :
    aesCipherFlattenLogical size (aesCipherUnflattenLogical size v)=v := by
  funext i
  simp only [aesCipherUnflattenLogical,aesCipherFlattenLogical,aes_cipher_flat_unflat_logical_wires]

end CryptoQUBO
