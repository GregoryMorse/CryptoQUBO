module
public import CryptoQUBO.AesGenericSboxLayerQubo
@[expose] public section
set_option autoImplicit false
set_option linter.defProp false
namespace CryptoQUBO

def AesVariableAuxByteCertificate (byteAux : Nat) :=
  {qubo : Quadratic (16+byteAux) // Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceSbox ab.1) ∧ ∀ z, 0≤qubo.eval z}

def AesVariableAuxByteCertificate.qubo {byteAux : Nat}
    (byte : AesVariableAuxByteCertificate byteAux) : Quadratic (16+byteAux) := byte.val

def AesVariableAuxByteCertificate.encodes {byteAux : Nat}
    (byte : AesVariableAuxByteCertificate byteAux) : Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => byte.qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceSbox ab.1) := byte.property.1

def AesVariableAuxByteCertificate.nonnegative {byteAux : Nat}
    (byte : AesVariableAuxByteCertificate byteAux) (z : Assignment (16+byteAux)) :
    0≤byte.qubo.eval z := byte.property.2 z

variable {byteAux : Nat} (byte : AesVariableAuxByteCertificate byteAux)

theorem aes_variable_aux_sbox_layer_encodes :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (byteAux*16)) =>
        (aesSboxLayerQubo byte.qubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesSubBytesReference states.1) :=
  aes_sbox_layer_qubo_encodes byte.qubo aesReferenceSbox byte.encodes

theorem aes_variable_aux_sbox_layer_nonnegative (z : Assignment (256+byteAux*16)) :
    0≤(aesSboxLayerQubo byte.qubo).eval z :=
  aes_sbox_layer_qubo_global_nonnegative byte.qubo byte.nonnegative z

end CryptoQUBO
