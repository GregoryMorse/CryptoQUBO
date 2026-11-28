module
public import CryptoQUBO.AesGenericCipherQuboSemantics
public import CryptoQUBO.AesTowerCipherQuboFamily
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

theorem aes_tower_cipher_qubo_zero_output (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size))
    (s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)))
    (hz : ((aesTowerCipherQubo byte) size).eval (joinAssignment v s)=0) :
    aesCipherStateAt size v (aesRoundCount size+1)=
      aesRectLsbAssignment (aesEncryptReference size
        (aesKeyTraceOriginalKey size (aesCipherKeyBits size v))
        (aesRectLsbDecode (n:=4) (aesCipherStateAt size v 0))) := by
  have hg := ((aes_tower_cipher_qubo_encodes_trace byte) size).zero_iff v |>.mp ⟨s,hz⟩
  exact aes_cipher_trace_graph_output size v hg

end CryptoQUBO
