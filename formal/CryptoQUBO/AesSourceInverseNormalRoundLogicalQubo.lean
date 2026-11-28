module
public import CryptoQUBO.AesGenericNormalRoundQuboCore
public import CryptoQUBO.AesVariableAuxInverseByteCertificate
public import CryptoQUBO.AesSourceInverseRoundWires
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)

def aesSourceInverseRoundSubLift : Quadratic (640+byteAux*16) :=
  quboLiftQubo (a:=(byteAux*16)) aesSourceInverseRoundSubWires
    (aesSboxLayerQubo (a:=byteAux) byte.qubo)

def aesSourceInverseRoundMixLift : Quadratic (640+512) :=
  quboLiftQubo (a:=512) aesSourceInverseRoundMixWires
    (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)

def aesSourceInverseRoundAddLift : Quadratic (640+128) :=
  quboLiftQubo (a:=128) aesSourceInverseRoundAddWires aesAddRoundKeyQubo

def aesSourceInverseNormalRoundLogicalQubo : Quadratic (640+((byteAux*16+512)+128)) :=
  quboSharedPair (n:=640) (a:=(byteAux*16+512)) (b:=128)
    (quboSharedPair (n:=640) (a:=(byteAux*16)) (b:=512)
      (aesSourceInverseRoundSubLift byte) aesSourceInverseRoundMixLift) aesSourceInverseRoundAddLift

theorem aes_source_inverse_normal_round_qubo_eval (states : Assignment 640)
    (subAux : Assignment (byteAux*16)) (mixAux : Assignment 512) (addAux : Assignment 128) :
    (aesSourceInverseNormalRoundLogicalQubo byte).eval
      (joinAssignment states (joinAssignment (joinAssignment subAux mixAux) addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRoundStateSlice states 3)
            (aesRoundStateSlice states 0)) subAux) +
        (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).eval
          (joinAssignment (joinAssignment (aesRoundStateSlice states 4)
            (aesShiftRowsLsb (aesRoundStateSlice states 3))) mixAux) +
        aesAddRoundKeyQubo.eval
          (joinAssignment (joinAssignment (joinAssignment (aesRoundStateSlice states 2)
            (aesRoundStateSlice states 1)) (aesRoundStateSlice states 4)) addAux) := by
  rw [aesSourceInverseNormalRoundLogicalQubo,qubo_shared_pair_eval,qubo_shared_pair_eval,
    aesSourceInverseRoundSubLift,aesSourceInverseRoundMixLift,aesSourceInverseRoundAddLift,
    qubo_lift_qubo_eval,qubo_lift_qubo_eval,qubo_lift_qubo_eval,
    aes_source_inverse_round_sub_wires_slice,aes_source_inverse_round_mix_wires_slice,
    aes_source_inverse_round_add_wires_slice]

theorem aes_source_inverse_normal_round_qubo_global_nonnegative
    (z : Assignment (640+((byteAux*16+512)+128))) :
    0≤(aesSourceInverseNormalRoundLogicalQubo byte).eval z := by
  have hs : ∀ x, 0≤(aesSourceInverseRoundSubLift byte).eval x :=
    qubo_lift_qubo_global_nonnegative (a:=(byteAux*16)) aesSourceInverseRoundSubWires
      (aesSboxLayerQubo (a:=byteAux) byte.qubo)
      (aes_variable_aux_inverse_sbox_layer_nonnegative byte)
  have hm : ∀ x, 0≤aesSourceInverseRoundMixLift.eval x :=
    qubo_lift_qubo_global_nonnegative (a:=512) aesSourceInverseRoundMixWires
      (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
      aes_mixcolumns_inverse_layer_global_nonnegative
  have ha : ∀ x, 0≤aesSourceInverseRoundAddLift.eval x :=
    qubo_lift_qubo_global_nonnegative (a:=128) aesSourceInverseRoundAddWires aesAddRoundKeyQubo
      aes_addroundkey_qubo_global_nonnegative
  exact qubo_shared_pair_global_nonnegative (n:=640) (a:=(byteAux*16+512)) (b:=128) _ _
    (qubo_shared_pair_global_nonnegative (n:=640) (a:=(byteAux*16)) (b:=512) _ _ hs hm) ha z

theorem aes_source_inverse_normal_round_qubo_eval_bytes (states : Fin 5 → AesState)
    (subAux : Assignment (byteAux*16)) (mixAux : Assignment 512) (addAux : Assignment 128) :
    (aesSourceInverseNormalRoundLogicalQubo byte).eval (joinAssignment (aesNormalRoundLogicalAssignment states)
      (joinAssignment (joinAssignment subAux mixAux) addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment (states 3))
            (aesRectLsbAssignment (states 0))) subAux) +
        (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment (states 4))
            (aesRectLsbAssignment (aesShiftRowsReference (states 3)))) mixAux) +
        aesAddRoundKeyQubo.eval
          (joinAssignment (joinAssignment (joinAssignment (aesRectLsbAssignment (states 2))
            (aesRectLsbAssignment (states 1))) (aesRectLsbAssignment (states 4))) addAux) := by
  simpa only [aesNormalRoundLogicalAssignment,aes_round_state_slice_pack,
    aes_rect_lsb_shift_rows] using (aes_source_inverse_normal_round_qubo_eval byte)
      (aesNormalRoundLogicalAssignment states) subAux mixAux addAux

theorem aes_source_inverse_normal_round_qubo_encodes_constraints :
    Encodes
      (fun (states : Fin 5 → AesState) (aux : Assignment ((byteAux*16+512)+128)) =>
        (aesSourceInverseNormalRoundLogicalQubo byte).eval
          (joinAssignment (aesNormalRoundLogicalAssignment states) aux))
      (fun states =>
        (states 0=aesInverseSubBytesReference (states 3) ∧
          aesShiftRowsReference (states 3)=aesInverseMixColumnsStateReference (states 4)) ∧
            states 4=aesAddRoundKeyReference (states 2) (states 1)) := by
  let es : (Fin 5 → AesState) → Assignment (byteAux*16) → Int := fun states aux =>
    (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval (joinAssignment
      (joinAssignment (aesRectLsbAssignment (states 3)) (aesRectLsbAssignment (states 0))) aux)
  let em : (Fin 5 → AesState) → Assignment 512 → Int := fun states aux =>
    (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).eval (joinAssignment
      (joinAssignment (aesRectLsbAssignment (states 4))
        (aesRectLsbAssignment (aesShiftRowsReference (states 3)))) aux)
  let ea : (Fin 5 → AesState) → Assignment 128 → Int := fun states aux =>
    aesAddRoundKeyQubo.eval (joinAssignment (joinAssignment
      (joinAssignment (aesRectLsbAssignment (states 2)) (aesRectLsbAssignment (states 1)))
        (aesRectLsbAssignment (states 4))) aux)
  have hs : Encodes es (fun states => states 0=aesInverseSubBytesReference (states 3)) :=
    ⟨fun states aux => (aes_variable_aux_inverse_sbox_layer_encodes byte).nonnegative
      (states 3,states 0) aux,
      fun states => (aes_variable_aux_inverse_sbox_layer_encodes byte).zero_iff (states 3,states 0)⟩
  have hm : Encodes em (fun states =>
      aesShiftRowsReference (states 3)=aesInverseMixColumnsStateReference (states 4)) :=
    ⟨fun states aux => aes_mixcolumns_inverse_layer_qubo_encodes.nonnegative
      (states 4,aesShiftRowsReference (states 3)) aux,
      fun states => aes_mixcolumns_inverse_layer_qubo_encodes.zero_iff
        (states 4,aesShiftRowsReference (states 3))⟩
  have ha : Encodes ea (fun states => states 4=aesAddRoundKeyReference (states 2) (states 1)) :=
    ⟨fun states aux => aes_addroundkey_qubo_encodes_bytes.nonnegative (states 2,states 1,states 4) aux,
      fun states => aes_addroundkey_qubo_encodes_bytes.zero_iff (states 2,states 1,states 4)⟩
  have hsum := encodes_sum (encodes_sum hs hm) ha
  refine ⟨fun _ _ => (aes_source_inverse_normal_round_qubo_global_nonnegative byte) _,?_⟩
  intro states
  constructor
  · rintro ⟨aux,hz⟩
    let sm : Assignment (byteAux*16+512) := fun i => aux (inputIndex (byteAux*16+512) 128 i)
    let s : Assignment (byteAux*16) := fun i => sm (inputIndex (byteAux*16) 512 i)
    let m : Assignment 512 := fun i => sm (auxIndex (byteAux*16) 512 i)
    let a : Assignment 128 := fun i => aux (auxIndex (byteAux*16+512) 128 i)
    have hsm : joinAssignment s m=sm := join_assignment_split (byteAux*16) 512 sm
    have haux : joinAssignment (joinAssignment s m) a=aux := by
      rw [hsm]
      exact join_assignment_split (byteAux*16+512) 128 aux
    rw [←haux,aes_source_inverse_normal_round_qubo_eval_bytes] at hz
    exact (hsum.zero_iff states).mp ⟨((s,m),a),hz⟩
  · intro hr
    obtain ⟨⟨⟨s,m⟩,a⟩,hz⟩ := (hsum.zero_iff states).mpr hr
    refine ⟨joinAssignment (joinAssignment s m) a,?_⟩
    rw [aes_source_inverse_normal_round_qubo_eval_bytes]
    exact hz

theorem aes_source_inverse_normal_round_constraints_iff_forward (states : Fin 5 → AesState) :
    ((states 0=aesInverseSubBytesReference (states 3) ∧
      aesShiftRowsReference (states 3)=aesInverseMixColumnsStateReference (states 4)) ∧
        states 4=aesAddRoundKeyReference (states 2) (states 1)) ↔
    ((states 3=aesSubBytesReference (states 0) ∧
      states 4=aesMixColumnsStateReference (aesShiftRowsReference (states 3))) ∧
        states 2=aesAddRoundKeyReference (states 4) (states 1)) := by
  constructor
  · rintro ⟨⟨hs,hm⟩,ha⟩
    refine ⟨⟨?_,?_⟩,?_⟩
    · rw [hs,aes_subbytes_inverse_reference]
    · rw [hm,aes_mixcolumns_state_inverse_reference]
    · rw [ha,aes_add_round_key_twice]
  · rintro ⟨⟨hs,hm⟩,ha⟩
    refine ⟨⟨?_,?_⟩,?_⟩
    · rw [hs,aes_inverse_subbytes_reference]
    · rw [hm,aes_inverse_mixcolumns_state_reference]
    · rw [ha,aes_add_round_key_twice]

theorem aes_source_inverse_normal_round_qubo_encodes_forward_constraints :
    Encodes
      (fun (states : Fin 5 → AesState) (aux : Assignment ((byteAux*16+512)+128)) =>
        (aesSourceInverseNormalRoundLogicalQubo byte).eval
          (joinAssignment (aesNormalRoundLogicalAssignment states) aux))
      (fun states =>
        (states 3=aesSubBytesReference (states 0) ∧
          states 4=aesMixColumnsStateReference (aesShiftRowsReference (states 3))) ∧
            states 2=aesAddRoundKeyReference (states 4) (states 1)) :=
  ⟨(aes_source_inverse_normal_round_qubo_encodes_constraints byte).nonnegative,
    fun states => ((aes_source_inverse_normal_round_qubo_encodes_constraints byte).zero_iff states).trans
      (aes_source_inverse_normal_round_constraints_iff_forward states)⟩

theorem aes_source_inverse_normal_round_constraints_iff_reference (input key output : AesState) :
    (∃ (sub mixed : AesState) (aux : Assignment ((byteAux*16+512)+128)),
      (aesSourceInverseNormalRoundLogicalQubo byte).eval (joinAssignment (aesNormalRoundLogicalAssignment
        (aesNormalRoundConstraintStates input key output sub mixed)) aux)=0) ↔
      output=aesNormalRoundReference input key := by
  constructor
  · rintro ⟨sub,mixed,aux,hz⟩
    have h := ((aes_source_inverse_normal_round_qubo_encodes_forward_constraints byte).zero_iff
      (aesNormalRoundConstraintStates input key output sub mixed)).mp ⟨aux,hz⟩
    simp only [aesNormalRoundConstraintStates] at h
    obtain ⟨⟨hs,hm⟩,ha⟩ := h
    rw [hm,hs] at ha
    exact ha
  · intro h
    let sub := aesSubBytesReference input
    let mixed := aesMixColumnsStateReference (aesShiftRowsReference sub)
    have hc : (sub=aesSubBytesReference input ∧
      mixed=aesMixColumnsStateReference (aesShiftRowsReference sub)) ∧
        output=aesAddRoundKeyReference mixed key := ⟨⟨rfl,rfl⟩,h⟩
    obtain ⟨aux,ha⟩ := ((aes_source_inverse_normal_round_qubo_encodes_forward_constraints byte).zero_iff
      (aesNormalRoundConstraintStates input key output sub mixed)).mpr (by
        change (sub=aesSubBytesReference input ∧
          mixed=aesMixColumnsStateReference (aesShiftRowsReference sub)) ∧
            output=aesAddRoundKeyReference mixed key
        exact hc)
    exact ⟨sub,mixed,aux,ha⟩

end CryptoQUBO
