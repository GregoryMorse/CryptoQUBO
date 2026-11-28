module
public import CryptoQUBO.AesGenericSboxLayerQubo
@[expose] public section
set_option autoImplicit false
set_option linter.defProp false
namespace CryptoQUBO

def AesVariableAuxInverseByteCertificate (byteAux : Nat) :=
  {qubo : Quadratic (16+byteAux) // Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceInverseSbox ab.1) ∧ ∀ z, 0≤qubo.eval z}

def AesVariableAuxInverseByteCertificate.qubo {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) : Quadratic (16+byteAux) := byte.val

def AesVariableAuxInverseByteCertificate.encodes {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) : Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => byte.qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceInverseSbox ab.1) := byte.property.1

def AesVariableAuxInverseByteCertificate.nonnegative {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (z : Assignment (16+byteAux)) :
    0≤byte.qubo.eval z := byte.property.2 z

variable {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)

theorem aes_variable_aux_inverse_sbox_layer_encodes :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (byteAux*16)) =>
        (aesSboxLayerQubo byte.qubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesInverseSubBytesReference states.1) :=
  aes_sbox_layer_qubo_encodes byte.qubo aesReferenceInverseSbox byte.encodes

theorem aes_variable_aux_inverse_sbox_layer_nonnegative (z : Assignment (256+byteAux*16)) :
    0≤(aesSboxLayerQubo byte.qubo).eval z :=
  aes_sbox_layer_qubo_global_nonnegative byte.qubo byte.nonnegative z

end CryptoQUBO
