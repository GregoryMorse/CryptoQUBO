module
public import CryptoQUBO.AesGenericCipherQuboPhysical
public import CryptoQUBO.AesTowerCipherQuboSemantics
public import CryptoQUBO.AesTowerCipherQuboWitness
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def AesTowerCipherPhysicalWitness (size : AesKeySize) (key : AesOriginalKey size)
    (input output : AesState) : Prop :=
  ∃ (v : Assignment (aesCipherLogicalCount size))
    (s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))),
    aesKeyTraceOriginalKey size (aesCipherKeyBits size v)=key ∧
    aesCipherStateAt size v 0=aesRectLsbAssignment input ∧
    aesCipherStateAt size v (aesRoundCount size+1)=aesRectLsbAssignment output ∧
    ((aesTowerCipherQubo byte) size).eval (joinAssignment v s)=0

theorem aes_tower_cipher_physical_witness_iff_encrypt (size : AesKeySize)
    (key : AesOriginalKey size) (input output : AesState) :
    (AesTowerCipherPhysicalWitness byte) size key input output ↔
      output=aesEncryptReference size key input := by
  constructor
  · rintro ⟨v,s,hkey,hinput,houtput,hzero⟩
    have he := (aes_tower_cipher_qubo_zero_output byte) size v s hzero
    rw [hkey,hinput,aes_rect_decode_assignment,houtput] at he
    exact aes_rect_assignment_injective 4 he
  · intro h
    subst output
    obtain ⟨s,hs⟩ := (aes_tower_cipher_canonical_zero_witness byte) size key input
    refine ⟨aesForward32CipherCanonicalLogical size key input,s,?_,?_,?_,hs⟩
    · rw [aesForward32CipherCanonicalLogical,aesCipherLogicalOfTrace,
        aes_cipher_key_bits_logical_pack,aes_cipher_expanded_trace_original_key]
    · exact aes_cipher_logical_of_trace_input size _ input _ _
    · exact aes_cipher_logical_of_trace_output size _ input _ _

theorem aes_tower_cipher_physical_witness_iff_decrypt (size : AesKeySize)
    (key : AesOriginalKey size) (input output : AesState) :
    (AesTowerCipherPhysicalWitness byte) size key input output ↔
      aesDecryptReference size key output=input := by
  rw [aes_tower_cipher_physical_witness_iff_encrypt]
  constructor
  · intro h
    rw [h,aes_decrypt_encrypt_reference]
  · intro h
    have he := congrArg (aesEncryptReference size key) h
    simpa only [aes_encrypt_decrypt_reference] using he

theorem aes_tower_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherLogicalCount size+
      constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) :
    0≤((aesTowerCipherQubo byte) size).eval z := by
  let n := aesCipherLogicalCount size
  let a := constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)
  let v : Assignment n := fun i => z (inputIndex n a i)
  let s : Assignment a := fun i => z (auxIndex n a i)
  have hz : joinAssignment v s=z := join_assignment_split n a z
  rw [←hz]
  exact ((aes_tower_cipher_qubo_encodes_trace byte) size).nonnegative v s

end CryptoQUBO
