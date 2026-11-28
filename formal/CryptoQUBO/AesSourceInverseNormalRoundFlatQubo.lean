module
public import CryptoQUBO.AesSourceInverseNormalRoundLogicalQubo
public import CryptoQUBO.AesGenericNormalRoundQuboSemantics
public import CryptoQUBO.AesVariableAuxRoundFlattening
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)

def aesSourceInverseNormalRoundQubo :
    Quadratic (384+(256+((byteAux*16+512)+128))) :=
  existentialPrimaryQubo 384 256 ((byteAux*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte)

theorem aes_source_inverse_normal_round_flat_eval (external : Assignment 384)
    (intermediate : Assignment 256) (aux : Assignment ((byteAux*16+512)+128)) :
    (aesSourceInverseNormalRoundQubo byte).eval
      (joinAssignment external (joinAssignment intermediate aux)) =
      (aesSourceInverseNormalRoundLogicalQubo byte).eval
        (joinAssignment (joinAssignment external intermediate) aux) :=
  existential_primary_qubo_eval 384 256 ((byteAux*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte) external intermediate aux

theorem aes_source_inverse_normal_round_flat_nonnegative
    (z : Assignment (384+(256+((byteAux*16+512)+128)))) :
    0≤(aesSourceInverseNormalRoundQubo byte).eval z :=
  existential_primary_global_nonnegative 384 256 ((byteAux*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte)
    (aes_source_inverse_normal_round_qubo_global_nonnegative byte) z

theorem aes_source_inverse_normal_round_flat_zero_iff_constraints (input key output : AesState) :
    (∃ aux : Assignment (256+((byteAux*16+512)+128)),
      (aesSourceInverseNormalRoundQubo byte).eval
        (joinAssignment (aesRoundExternalAssignment input key output) aux)=0) ↔
      ∃ (sub mixed : AesState) (aux : Assignment ((byteAux*16+512)+128)),
        (aesSourceInverseNormalRoundLogicalQubo byte).eval (joinAssignment
          (aesNormalRoundLogicalAssignment
            (aesNormalRoundConstraintStates input key output sub mixed)) aux)=0 := by
  constructor
  · rintro ⟨flatAux,hz⟩
    let intermediate : Assignment 256 := fun i => flatAux (inputIndex 256 ((byteAux*16+512)+128) i)
    let compAux : Assignment ((byteAux*16+512)+128) :=
      fun i => flatAux (auxIndex 256 ((byteAux*16+512)+128) i)
    let subBits : Assignment 128 := fun i => intermediate (inputIndex 128 128 i)
    let mixedBits : Assignment 128 := fun i => intermediate (auxIndex 128 128 i)
    let sub : AesState := aesRectLsbDecode (n:=4) subBits
    let mixed : AesState := aesRectLsbDecode (n:=4) mixedBits
    have hintermediate : joinAssignment (aesRectLsbAssignment sub)
        (aesRectLsbAssignment mixed)=intermediate := by
      rw [aes_rect_assignment_decode,aes_rect_assignment_decode]
      exact join_assignment_split 128 128 intermediate
    have hflat : joinAssignment intermediate compAux=flatAux :=
      join_assignment_split 256 ((byteAux*16+512)+128) flatAux
    rw [←hflat,aes_source_inverse_normal_round_flat_eval] at hz
    refine ⟨sub,mixed,compAux,?_⟩
    rw [aes_normal_round_logical_assignment_flat,hintermediate]
    exact hz
  · rintro ⟨sub,mixed,compAux,hz⟩
    refine ⟨joinAssignment
      (joinAssignment (aesRectLsbAssignment sub) (aesRectLsbAssignment mixed)) compAux,?_⟩
    rw [aes_source_inverse_normal_round_flat_eval,←aes_normal_round_logical_assignment_flat]
    exact hz

theorem aes_source_inverse_normal_round_flat_encodes_bytes :
    Encodes
      (fun (triple : AesState × AesState × AesState)
        (aux : Assignment (256+((byteAux*16+512)+128))) =>
        (aesSourceInverseNormalRoundQubo byte).eval
          (joinAssignment (aesRoundExternalAssignment triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesNormalRoundReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_source_inverse_normal_round_flat_nonnegative byte) _,?_⟩
  intro triple
  rw [aes_source_inverse_normal_round_flat_zero_iff_constraints,
    aes_source_inverse_normal_round_constraints_iff_reference]

theorem aes_source_inverse_normal_round_flat_encodes_bits :
    Encodes
      (fun (triple : Assignment 128 × Assignment 128 × Assignment 128)
        (aux : Assignment (256+((byteAux*16+512)+128))) =>
        (aesSourceInverseNormalRoundQubo byte).eval
          (joinAssignment (aesRoundExternalBits triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesNormalRoundLsbReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_source_inverse_normal_round_flat_nonnegative byte) _,?_⟩
  intro triple
  have h := (aes_source_inverse_normal_round_flat_encodes_bytes byte).zero_iff
    (aesRectLsbDecode (n:=4) triple.1,aesRectLsbDecode (n:=4) triple.2.1,
      aesRectLsbDecode (n:=4) triple.2.2)
  simpa only [aes_round_external_assignment_decode,aes_normal_round_lsb_graph] using h

end CryptoQUBO
