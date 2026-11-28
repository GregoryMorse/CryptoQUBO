module
public import CryptoQUBO.AesCipherFlatBoundary
public import CryptoQUBO.AesGenericCipherFlatQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherExternalKeyBits (size : AesKeySize) (x : Assignment (aesCipherExternalCount size)) :
    Assignment (aesKeyWords size*32) :=
  fun i => x (inputIndex (aesKeyWords size*32) 256 i)

theorem aes_cipher_external_assignment_split (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) :
    joinAssignment (aesCipherExternalKeyBits size x)
      (joinAssignment (aesCipherExternalInput size x) (aesCipherExternalOutput size x))=x := by
  have ht : joinAssignment (aesCipherExternalInput size x) (aesCipherExternalOutput size x)=
      (fun i => x (auxIndex (aesKeyWords size*32) 256 i)) :=
    join_assignment_split 128 128 (fun i => x (auxIndex (aesKeyWords size*32) 256 i))
  rw [ht]
  exact join_assignment_split (aesKeyWords size*32) 256 x

theorem aes_cipher_external_key_bits_injective (size : AesKeySize)
    (x y : Assignment (aesCipherExternalCount size))
    (hk : aesCipherExternalOriginalKey size x=aesCipherExternalOriginalKey size y) :
    aesCipherExternalKeyBits size x=aesCipherExternalKeyBits size y := by
  funext i
  let word : Fin (aesKeyWords size) := ⟨i.val/32,by have h := i.isLt; omega⟩
  let bit : Fin 32 := ⟨i.val%32,Nat.mod_lt _ (by decide)⟩
  have hw : aesCipherExternalKeyWord size x word=aesCipherExternalKeyWord size y word :=
    aes_source_word_decode_injective (congrFun hk word)
  have hbit := congrFun hw bit
  have hbound : word.val*32+bit.val<aesKeyWords size*32 := by
    have hword := word.isLt
    have hbit := bit.isLt
    omega
  have he : (⟨word.val*32+bit.val,hbound⟩ : Fin (aesKeyWords size*32))=i := by
    apply Fin.ext
    simp only [word,bit]
    omega
  change x (inputIndex (aesKeyWords size*32) 256 ⟨word.val*32+bit.val,hbound⟩)=
    y (inputIndex (aesKeyWords size*32) 256 ⟨word.val*32+bit.val,hbound⟩) at hbit
  rw [he] at hbit
  exact hbit

theorem aes_cipher_external_assignment_injective (size : AesKeySize)
    (x y : Assignment (aesCipherExternalCount size))
    (hk : aesCipherExternalOriginalKey size x=aesCipherExternalOriginalKey size y)
    (hi : aesCipherExternalInput size x=aesCipherExternalInput size y)
    (ho : aesCipherExternalOutput size x=aesCipherExternalOutput size y) : x=y := by
  have hbits := aes_cipher_external_key_bits_injective size x y hk
  calc
    x = joinAssignment (aesCipherExternalKeyBits size x)
      (joinAssignment (aesCipherExternalInput size x) (aesCipherExternalOutput size x)) :=
        (aes_cipher_external_assignment_split size x).symm
    _ = joinAssignment (aesCipherExternalKeyBits size y)
      (joinAssignment (aesCipherExternalInput size y) (aesCipherExternalOutput size y)) := by
        rw [hbits,hi,ho]
    _ = y := aes_cipher_external_assignment_split size y

def AesCipherExternalEncryptGraph (size : AesKeySize) (x : Assignment (aesCipherExternalCount size)) : Prop :=
  aesCipherExternalOutput size x=aesRectLsbAssignment (aesEncryptReference size
    (aesCipherExternalOriginalKey size x) (aesRectLsbDecode (n:=4) (aesCipherExternalInput size x)))

theorem aes_cipher_flat_trace_projection_iff_encrypt (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) :
    (∃ r : Assignment (aesCipherIntermediateCount size),
      AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) ↔
        AesCipherExternalEncryptGraph size x := by
  constructor
  · rintro ⟨r,hr⟩
    have ho := aes_cipher_trace_graph_output size _ hr
    rw [aes_cipher_unflatten_external_original_key,aes_cipher_unflatten_external_input,
      aes_cipher_unflatten_external_output] at ho
    exact ho
  · intro hg
    let key := aesCipherExternalOriginalKey size x
    let input := aesRectLsbDecode (n:=4) (aesCipherExternalInput size x)
    let v := aesForward32CipherCanonicalLogical size key input
    let flat := aesCipherFlattenLogical size v
    let x' : Assignment (aesCipherExternalCount size) :=
      fun i => flat (inputIndex (aesCipherExternalCount size) (aesCipherIntermediateCount size) i)
    let r : Assignment (aesCipherIntermediateCount size) :=
      fun i => flat (auxIndex (aesCipherExternalCount size) (aesCipherIntermediateCount size) i)
    have hflat : joinAssignment x' r=flat :=
      join_assignment_split (aesCipherExternalCount size) (aesCipherIntermediateCount size) flat
    have hv : aesCipherUnflattenLogical size (joinAssignment x' r)=v := by
      rw [hflat]
      exact aes_cipher_unflatten_flatten_logical size v
    have hkey : aesKeyTraceOriginalKey size (aesCipherKeyBits size v)=key := by
      change aesKeyTraceOriginalKey size
        (aesCipherKeyBits size (aesForward32CipherCanonicalLogical size key input))=key
      rw [aesForward32CipherCanonicalLogical,aesCipherLogicalOfTrace,
        aes_cipher_key_bits_logical_pack,aes_cipher_expanded_trace_original_key]
    have hinput : aesCipherStateAt size v 0=aesCipherExternalInput size x := by
      have hi := aes_cipher_logical_of_trace_input size (aesExpandedWord size key) input
        (aesEncryptReference size key input) (aesNormalReferenceTrace (aesExpandedWord size key) input)
      simpa only [v,aesForward32CipherCanonicalLogical,input,aes_rect_assignment_decode] using hi
    have houtput : aesCipherStateAt size v (aesRoundCount size+1)=aesCipherExternalOutput size x := by
      have ho := aes_cipher_logical_of_trace_output size (aesExpandedWord size key) input
        (aesEncryptReference size key input) (aesNormalReferenceTrace (aesExpandedWord size key) input)
      change aesCipherExternalOutput size x=aesRectLsbAssignment (aesEncryptReference size key input) at hg
      exact ho.trans hg.symm
    have hk' := (aes_cipher_unflatten_external_original_key size x' r).symm
    have hi' := (aes_cipher_unflatten_external_input size x' r).symm
    have ho' := (aes_cipher_unflatten_external_output size x' r).symm
    rw [hv,hkey] at hk'
    rw [hv,hinput] at hi'
    rw [hv,houtput] at ho'
    have hx : x'=x := aes_cipher_external_assignment_injective size x' x hk' hi' ho'
    refine ⟨r,?_⟩
    rw [←hx,hv]
    exact aes_forward32_cipher_canonical_graph size key input

def AesCipherExternalDecryptGraph (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) : Prop :=
  aesDecryptReference size (aesCipherExternalOriginalKey size x)
    (aesRectLsbDecode (n:=4) (aesCipherExternalOutput size x))=
      aesRectLsbDecode (n:=4) (aesCipherExternalInput size x)

theorem aes_cipher_external_encrypt_iff_decrypt (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size)) :
    AesCipherExternalEncryptGraph size x ↔ AesCipherExternalDecryptGraph size x := by
  constructor
  · intro h
    have hd := congrArg (@aesRectLsbDecode 4) h
    simp only [aes_rect_decode_assignment] at hd
    change aesDecryptReference size (aesCipherExternalOriginalKey size x)
      (aesRectLsbDecode (n:=4) (aesCipherExternalOutput size x))=_
    rw [hd,aes_decrypt_encrypt_reference]
  · intro h
    have he := congrArg (aesEncryptReference size (aesCipherExternalOriginalKey size x)) h
    simp only [aes_encrypt_decrypt_reference] at he
    have hb := congrArg (@aesRectLsbAssignment 4) he
    simpa only [AesCipherExternalEncryptGraph,aes_rect_assignment_decode] using hb

end CryptoQUBO
