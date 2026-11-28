module
public import CryptoQUBO.AesNormalRoundQuboFlat
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesNormalRoundLsbReference (input key : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesNormalRoundReference
    (aesRectLsbDecode (n:=4) input) (aesRectLsbDecode (n:=4) key))

def aesInverseNormalRoundLsbReference (input key : Assignment 128) : Assignment 128 :=
  aesRectLsbAssignment (aesInverseNormalRoundReference
    (aesRectLsbDecode (n:=4) input) (aesRectLsbDecode (n:=4) key))

def aesRoundExternalBits (input key output : Assignment 128) : Assignment 384 :=
  joinAssignment (joinAssignment input key) output

theorem aes_round_external_assignment_decode (input key output : Assignment 128) :
    aesRoundExternalAssignment (aesRectLsbDecode (n:=4) input)
      (aesRectLsbDecode (n:=4) key) (aesRectLsbDecode (n:=4) output) =
        aesRoundExternalBits input key output := by
  simp only [aesRoundExternalAssignment,aesRoundExternalBits,aes_rect_assignment_decode]

theorem aes_normal_round_lsb_graph (input key output : Assignment 128) :
    aesRectLsbDecode (n:=4) output =
      aesNormalRoundReference (aesRectLsbDecode (n:=4) input)
        (aesRectLsbDecode (n:=4) key) ↔ output=aesNormalRoundLsbReference input key := by
  constructor
  · intro h
    have he := congrArg (@aesRectLsbAssignment 4) h
    simpa only [aes_rect_assignment_decode,aesNormalRoundLsbReference] using he
  · intro h
    have hd := congrArg (@aesRectLsbDecode 4) h
    simpa only [aesNormalRoundLsbReference,aes_rect_decode_assignment] using hd

theorem aes_inverse_normal_round_lsb_reference (input key : Assignment 128) :
    aesInverseNormalRoundLsbReference (aesNormalRoundLsbReference input key) key=input := by
  rw [aesInverseNormalRoundLsbReference,aesNormalRoundLsbReference,
    aes_rect_decode_assignment,aes_inverse_normal_round_reference,aes_rect_assignment_decode]

theorem aes_normal_round_inverse_lsb_reference (input key : Assignment 128) :
    aesNormalRoundLsbReference (aesInverseNormalRoundLsbReference input key) key=input := by
  rw [aesNormalRoundLsbReference,aesInverseNormalRoundLsbReference,
    aes_rect_decode_assignment,aes_normal_round_inverse_reference,aes_rect_assignment_decode]

end CryptoQUBO
