module
public import CryptoQUBO.AesGenericNormalRoundQuboSemantics
public import CryptoQUBO.AesTowerNormalRoundQuboCore
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

theorem aes_tower_normal_round_flat_assignment_assoc (external : Assignment 384)
    (intermediate : Assignment 256) (aux : Assignment 1888) :
    joinAssignment (joinAssignment external intermediate) aux =
      joinAssignment external (joinAssignment intermediate aux) := by
  funext i
  exact join_assignment_assoc_at external intermediate aux i

theorem aes_tower_normal_round_flat_zero_iff_constraints (input key output : AesState) :
    (∃ aux : Assignment 2144, (aesTowerNormalRoundQubo byte).eval
      (joinAssignment (aesRoundExternalAssignment input key output) aux)=0) ↔
        (∃ (sub mixed : AesState) (aux : Assignment 1888),
          (aesTowerNormalRoundQubo byte).eval (joinAssignment
            (aesNormalRoundLogicalAssignment
              (aesNormalRoundConstraintStates input key output sub mixed)) aux)=0) := by
  constructor
  · rintro ⟨flatAux,hz⟩
    let intermediate : Assignment 256 := fun i => flatAux (inputIndex 256 1888 i)
    let compAux : Assignment 1888 := fun i => flatAux (auxIndex 256 1888 i)
    let subBits : Assignment 128 := fun i => intermediate (inputIndex 128 128 i)
    let mixedBits : Assignment 128 := fun i => intermediate (auxIndex 128 128 i)
    let sub : AesState := aesRectLsbDecode (n:=4) subBits
    let mixed : AesState := aesRectLsbDecode (n:=4) mixedBits
    have hintermediate : joinAssignment (aesRectLsbAssignment sub)
        (aesRectLsbAssignment mixed)=intermediate := by
      rw [aes_rect_assignment_decode,aes_rect_assignment_decode]
      exact join_assignment_split 128 128 intermediate
    have hflat : joinAssignment intermediate compAux=flatAux :=
      join_assignment_split 256 1888 flatAux
    refine ⟨sub,mixed,compAux,?_⟩
    rw [aes_normal_round_logical_assignment_flat,hintermediate,
      aes_tower_normal_round_flat_assignment_assoc,hflat]
    exact hz
  · rintro ⟨sub,mixed,compAux,hz⟩
    refine ⟨joinAssignment
      (joinAssignment (aesRectLsbAssignment sub) (aesRectLsbAssignment mixed)) compAux,?_⟩
    rw [←aes_tower_normal_round_flat_assignment_assoc,←aes_normal_round_logical_assignment_flat]
    exact hz

theorem aes_tower_normal_round_flat_encodes_bytes :
    Encodes
      (fun (triple : AesState × AesState × AesState) (aux : Assignment 2144) =>
        (aesTowerNormalRoundQubo byte).eval
          (joinAssignment (aesRoundExternalAssignment triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesNormalRoundReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_tower_normal_round_qubo_global_nonnegative byte) _,?_⟩
  intro triple
  rw [aes_tower_normal_round_flat_zero_iff_constraints,
    aes_tower_normal_round_constraints_iff_reference]

theorem aes_tower_normal_round_flat_encodes_bits :
    Encodes
      (fun (triple : Assignment 128 × Assignment 128 × Assignment 128)
        (aux : Assignment 2144) => (aesTowerNormalRoundQubo byte).eval
          (joinAssignment (aesRoundExternalBits triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesNormalRoundLsbReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_tower_normal_round_qubo_global_nonnegative byte) _,?_⟩
  intro triple
  have h := (aes_tower_normal_round_flat_encodes_bytes byte).zero_iff
    (aesRectLsbDecode (n:=4) triple.1,aesRectLsbDecode (n:=4) triple.2.1,
      aesRectLsbDecode (n:=4) triple.2.2)
  simpa only [aes_round_external_assignment_decode,aes_normal_round_lsb_graph] using h

theorem aes_tower_normal_round_flat_zero_iff_inverse (input key output : Assignment 128) :
    (∃ aux : Assignment 2144, (aesTowerNormalRoundQubo byte).eval
      (joinAssignment (aesRoundExternalBits input key output) aux)=0) ↔
        aesInverseNormalRoundLsbReference output key=input := by
  rw [(aes_tower_normal_round_flat_encodes_bits byte).zero_iff (input,key,output)]
  change (output=aesNormalRoundLsbReference input key) ↔
    aesInverseNormalRoundLsbReference output key=input
  constructor
  · intro h
    rw [h,aes_inverse_normal_round_lsb_reference]
  · intro h
    have he := congrArg (fun state => aesNormalRoundLsbReference state key) h
    simpa only [aes_normal_round_inverse_lsb_reference] using he

theorem aes_tower_normal_round_flat_witness (input key : Assignment 128) :
    ∃ aux : Assignment 2144, (aesTowerNormalRoundQubo byte).eval
      (joinAssignment (aesRoundExternalBits input key (aesNormalRoundLsbReference input key))
        aux)=0 :=
  ((aes_tower_normal_round_flat_encodes_bits byte).zero_iff
    (input,key,aesNormalRoundLsbReference input key)).mpr rfl

end CryptoQUBO
