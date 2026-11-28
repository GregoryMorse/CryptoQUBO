module
public import CryptoQUBO.AesCipherFlatCoordinates
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherExternalKeyWord (size : AesKeySize) (x : Assignment (aesCipherExternalCount size))
    (word : Fin (aesKeyWords size)) : Assignment 32 :=
  fun bit => x (inputIndex (aesKeyWords size*32) 256
    ⟨word.val*32+bit.val,by have hw := word.isLt; have hb := bit.isLt; omega⟩)

def aesCipherExternalOriginalKey (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) : AesOriginalKey size :=
  fun word => aesSourceWordDecode (aesCipherExternalKeyWord size x word)

def aesCipherExternalInput (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) : Assignment 128 :=
  fun bit => x (auxIndex (aesKeyWords size*32) 256 (inputIndex 128 128 bit))

def aesCipherExternalOutput (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) : Assignment 128 :=
  fun bit => x (auxIndex (aesKeyWords size*32) 256 (auxIndex 128 128 bit))

theorem aes_cipher_unflatten_external_original_key (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) (r : Assignment (aesCipherIntermediateCount size)) :
    aesKeyTraceOriginalKey size (aesCipherKeyBits size
      (aesCipherUnflattenLogical size (joinAssignment x r)))=aesCipherExternalOriginalKey size x := by
  funext word
  change aesSourceWordDecode _=aesSourceWordDecode _
  apply congrArg aesSourceWordDecode
  funext bit
  have hk : word.val<aesExpandedWordCount size := by
    have hn := aes_key_words_lt_expanded size
    have hw := word.isLt
    omega
  have hw : word.val*32+bit.val<aesKeyWords size*32 := by
    have h := word.isLt
    have hb := bit.isLt
    omega
  let orig : Fin (aesCipherLogicalCount size) :=
    inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesKeyTraceIndex size word.val hk bit)
  have hf : aesCipherFlatLogicalWires size orig =
      inputIndex (aesCipherExternalCount size) (aesCipherIntermediateCount size)
        (inputIndex (aesKeyWords size*32) 256 ⟨word.val*32+bit.val,hw⟩) := by
    apply Fin.ext
    change aesCipherFlatLogicalIndex size (word.val*32+bit.val)=word.val*32+bit.val
    exact aes_cipher_flat_index_initial_word size word bit
  rw [aes_key_trace_word_at size _ word.val hk]
  change joinAssignment x r (aesCipherFlatLogicalWires size orig)=
    x (inputIndex (aesKeyWords size*32) 256 ⟨word.val*32+bit.val,hw⟩)
  rw [hf]
  exact joinAssignment_input x r _

theorem aes_cipher_unflatten_external_input (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) (r : Assignment (aesCipherIntermediateCount size)) :
    aesCipherStateAt size (aesCipherUnflattenLogical size (joinAssignment x r)) 0=
      aesCipherExternalInput size x := by
  have h0 : 0<aesCipherStateCount size := by unfold aesCipherStateCount; omega
  funext bit
  let orig : Fin (aesCipherLogicalCount size) :=
    auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesCipherStateIndex size ⟨0,h0⟩ bit)
  have hf : aesCipherFlatLogicalWires size orig=
      inputIndex (aesCipherExternalCount size) (aesCipherIntermediateCount size)
        (auxIndex (aesKeyWords size*32) 256 (inputIndex 128 128 bit)) := by
    apply Fin.ext
    dsimp only [aesCipherFlatLogicalWires,orig,auxIndex,inputIndex,aesCipherStateIndex]
    simpa only [Nat.zero_mul,Nat.zero_add] using aes_cipher_flat_index_plaintext size bit
  simp only [aesCipherStateAt,dite_eq_left h0]
  change joinAssignment x r (aesCipherFlatLogicalWires size orig)=
    x (auxIndex (aesKeyWords size*32) 256 (inputIndex 128 128 bit))
  rw [hf]
  exact joinAssignment_input x r _

theorem aes_cipher_unflatten_external_output (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) (r : Assignment (aesCipherIntermediateCount size)) :
    aesCipherStateAt size (aesCipherUnflattenLogical size (joinAssignment x r))
      (aesRoundCount size+1)=aesCipherExternalOutput size x := by
  have hl : aesRoundCount size+1<aesCipherStateCount size := by unfold aesCipherStateCount; omega
  funext bit
  let orig : Fin (aesCipherLogicalCount size) :=
    auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesCipherStateIndex size ⟨aesRoundCount size+1,hl⟩ bit)
  have hf : aesCipherFlatLogicalWires size orig=
      inputIndex (aesCipherExternalCount size) (aesCipherIntermediateCount size)
        (auxIndex (aesKeyWords size*32) 256 (auxIndex 128 128 bit)) := by
    apply Fin.ext
    dsimp only [aesCipherFlatLogicalWires,orig,auxIndex,inputIndex,aesCipherStateIndex]
    simpa only [Nat.add_assoc] using aes_cipher_flat_index_ciphertext size bit
  simp only [aesCipherStateAt,dite_eq_left hl]
  change joinAssignment x r (aesCipherFlatLogicalWires size orig)=
    x (auxIndex (aesKeyWords size*32) 256 (auxIndex 128 128 bit))
  rw [hf]
  exact joinAssignment_input x r _

end CryptoQUBO
