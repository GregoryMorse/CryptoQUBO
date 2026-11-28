module
public import CryptoQUBO.AesGenericCipherQuboWitness
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_cipher_expanded_trace_original_key (size : AesKeySize) (key : AesOriginalKey size) :
    aesKeyTraceOriginalKey size (aesCipherKeyTraceOfWords size (aesExpandedWord size key))=key := by
  funext i
  change aesSourceWordDecode
    (aesKeyTraceWord size (aesCipherKeyTraceOfWords size (aesExpandedWord size key)) i.val)=key i
  have hi : i.val<aesExpandedWordCount size := by
    have hk := aes_key_words_lt_expanded size
    have h := i.isLt
    omega
  rw [aes_cipher_key_trace_of_words_at size _ i.val hi,
    aes_expanded_word_initial size key i,aes_source_word_decode_assignment]

theorem aes_cipher_logical_of_trace_input (size : AesKeySize) (words : Nat → AesWord)
    (input output : AesState) (trace : Nat → AesState) :
    aesCipherStateAt size (aesCipherLogicalOfTrace size words input output trace) 0=
      aesRectLsbAssignment input := by
  have h0 : 0<aesCipherStateCount size := by unfold aesCipherStateCount; omega
  simp [aesCipherStateAt,h0,aesCipherLogicalOfTrace,aes_cipher_state_slice_logical_pack,
    aesCipherStatesOfTrace]

theorem aes_cipher_logical_of_trace_output (size : AesKeySize) (words : Nat → AesWord)
    (input output : AesState) (trace : Nat → AesState) :
    aesCipherStateAt size (aesCipherLogicalOfTrace size words input output trace)
      (aesRoundCount size+1)=aesRectLsbAssignment output := by
  have hlast : aesRoundCount size+1<aesCipherStateCount size := by unfold aesCipherStateCount; omega
  simp [aesCipherStateAt,hlast,aesCipherLogicalOfTrace,aes_cipher_state_slice_logical_pack,
    aesCipherStatesOfTrace]

end CryptoQUBO
