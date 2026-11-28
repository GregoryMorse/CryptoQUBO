module
public import CryptoQUBO.AesSourceInverseLastRoundLogicalQubo
public import CryptoQUBO.AesVariableAuxRoundFlattening
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)

def aesSourceInverseLastRoundQubo : Quadratic (384+(128+(byteAux*16+128))) :=
  existentialPrimaryQubo 384 128 (byteAux*16+128) (aesSourceInverseLastRoundLogicalQubo byte)

theorem aes_source_inverse_last_round_flat_eval (external : Assignment 384)
    (sub : Assignment 128) (aux : Assignment (byteAux*16+128)) :
    (aesSourceInverseLastRoundQubo byte).eval (joinAssignment external (joinAssignment sub aux)) =
      (aesSourceInverseLastRoundLogicalQubo byte).eval
        (joinAssignment (joinAssignment external sub) aux) :=
  existential_primary_qubo_eval 384 128 (byteAux*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte) external sub aux

theorem aes_source_inverse_last_round_flat_nonnegative
    (z : Assignment (384+(128+(byteAux*16+128)))) :
    0≤(aesSourceInverseLastRoundQubo byte).eval z :=
  existential_primary_global_nonnegative 384 128 (byteAux*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte)
    (aes_source_inverse_last_round_qubo_global_nonnegative byte) z

theorem aes_source_inverse_last_round_flat_zero_iff_constraints (input key output : AesState) :
    (∃ aux : Assignment (128+(byteAux*16+128)), (aesSourceInverseLastRoundQubo byte).eval
      (joinAssignment (aesRoundExternalAssignment input key output) aux)=0) ↔
      ∃ (sub : AesState) (aux : Assignment (byteAux*16+128)),
        (aesSourceInverseLastRoundLogicalQubo byte).eval
          (joinAssignment (aesLastRoundLogicalAssignment ((input,key,output),sub)) aux)=0 := by
  constructor
  · rintro ⟨flatAux,hz⟩
    let subBits : Assignment 128 := fun i => flatAux (inputIndex 128 (byteAux*16+128) i)
    let compAux : Assignment (byteAux*16+128) := fun i => flatAux (auxIndex 128 (byteAux*16+128) i)
    let sub : AesState := aesRectLsbDecode (n:=4) subBits
    have hsub : aesRectLsbAssignment sub=subBits := aes_rect_assignment_decode (n:=4) subBits
    have hflat : joinAssignment subBits compAux=flatAux :=
      join_assignment_split 128 (byteAux*16+128) flatAux
    rw [←hflat,aes_source_inverse_last_round_flat_eval] at hz
    refine ⟨sub,compAux,?_⟩
    change (aesSourceInverseLastRoundLogicalQubo byte).eval (joinAssignment
      (joinAssignment (aesRoundExternalAssignment input key output)
        (aesRectLsbAssignment sub)) compAux)=0
    rw [hsub]
    exact hz
  · rintro ⟨sub,compAux,hz⟩
    refine ⟨joinAssignment (aesRectLsbAssignment sub) compAux,?_⟩
    rw [aes_source_inverse_last_round_flat_eval]
    exact hz

theorem aes_source_inverse_last_round_flat_encodes_bytes :
    Encodes
      (fun (triple : AesState × AesState × AesState)
        (aux : Assignment (128+(byteAux*16+128))) =>
        (aesSourceInverseLastRoundQubo byte).eval
          (joinAssignment (aesRoundExternalAssignment triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesLastRoundReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_source_inverse_last_round_flat_nonnegative byte) _,?_⟩
  intro triple
  rw [aes_source_inverse_last_round_flat_zero_iff_constraints]
  constructor
  · rintro ⟨sub,aux,hz⟩
    have hc := ((aes_source_inverse_last_round_qubo_encodes_forward_constraints byte).zero_iff (triple,sub)).mp ⟨aux,hz⟩
    obtain ⟨hs,ha⟩ := hc
    rw [hs] at ha
    exact ha
  · intro h
    let sub := aesSubBytesReference triple.1
    have hc : sub=aesSubBytesReference triple.1 ∧
        triple.2.2=aesAddRoundKeyReference (aesShiftRowsReference sub) triple.2.1 := ⟨rfl,h⟩
    obtain ⟨aux,hz⟩ :=
      ((aes_source_inverse_last_round_qubo_encodes_forward_constraints byte).zero_iff (triple,sub)).mpr hc
    exact ⟨sub,aux,hz⟩

theorem aes_source_inverse_last_round_flat_encodes_bits :
    Encodes
      (fun (triple : Assignment 128 × Assignment 128 × Assignment 128)
        (aux : Assignment (128+(byteAux*16+128))) =>
        (aesSourceInverseLastRoundQubo byte).eval
          (joinAssignment (aesRoundExternalBits triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesLastRoundLsbReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_source_inverse_last_round_flat_nonnegative byte) _,?_⟩
  intro triple
  have h := (aes_source_inverse_last_round_flat_encodes_bytes byte).zero_iff
    (aesRectLsbDecode (n:=4) triple.1,aesRectLsbDecode (n:=4) triple.2.1,
      aesRectLsbDecode (n:=4) triple.2.2)
  simpa only [aes_round_external_assignment_decode,aes_last_round_lsb_graph] using h

end CryptoQUBO
