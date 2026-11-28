module
public import CryptoQUBO.AesGenericNormalRoundQuboCore
public import CryptoQUBO.AesVariableAuxByteCertificate
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxByteCertificate byteAux)

def aesVariableAuxRoundSubLift : Quadratic (640+byteAux*16) :=
  quboLiftQubo (a:=(byteAux*16)) aesRoundSubWires
    (aesSboxLayerQubo (a:=byteAux) byte.qubo)

def aesVariableAuxNormalRoundLogicalQubo : Quadratic (640+((byteAux*16+256)+128)) :=
  quboSharedPair (n:=640) (a:=(byteAux*16+256)) (b:=128)
    (quboSharedPair (n:=640) (a:=(byteAux*16)) (b:=256)
      (aesVariableAuxRoundSubLift byte) aesForward32RoundMixLift) aesRoundAddLift

theorem aes_variable_aux_normal_round_qubo_eval (states : Assignment 640)
    (subAux : Assignment (byteAux*16)) (mixAux : Assignment 256) (addAux : Assignment 128) :
    (aesVariableAuxNormalRoundLogicalQubo byte).eval
      (joinAssignment states (joinAssignment (joinAssignment subAux mixAux) addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRoundStateSlice states 0)
            (aesRoundStateSlice states 3)) subAux) +
        (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo).eval
          (joinAssignment (joinAssignment (aesShiftRowsLsb (aesRoundStateSlice states 3))
            (aesRoundStateSlice states 4)) mixAux) +
        aesAddRoundKeyQubo.eval
          (joinAssignment (joinAssignment (joinAssignment (aesRoundStateSlice states 4)
            (aesRoundStateSlice states 1)) (aesRoundStateSlice states 2)) addAux) := by
  rw [aesVariableAuxNormalRoundLogicalQubo,qubo_shared_pair_eval,qubo_shared_pair_eval,
    aesVariableAuxRoundSubLift,aesForward32RoundMixLift,aesRoundAddLift,
    qubo_lift_qubo_eval,qubo_lift_qubo_eval,qubo_lift_qubo_eval,
    aes_round_sub_wires_slice,aes_round_mix_wires_slice,aes_round_add_wires_slice]

theorem aes_variable_aux_normal_round_qubo_global_nonnegative (z : Assignment (640+((byteAux*16+256)+128))) :
    0≤(aesVariableAuxNormalRoundLogicalQubo byte).eval z := by
  have hsub : ∀ x, 0≤(aesVariableAuxRoundSubLift byte).eval x :=
    qubo_lift_qubo_global_nonnegative (a:=(byteAux*16)) aesRoundSubWires
      (aesSboxLayerQubo (a:=byteAux) byte.qubo)
      (aes_variable_aux_sbox_layer_nonnegative byte)
  have hmix : ∀ x, 0≤aesForward32RoundMixLift.eval x :=
    qubo_lift_qubo_global_nonnegative (a:=256) aesRoundMixWires
      (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo)
      aes_mixcolumns_forward_layer_global_nonnegative
  have hadd : ∀ x, 0≤aesRoundAddLift.eval x :=
    qubo_lift_qubo_global_nonnegative (a:=128) aesRoundAddWires aesAddRoundKeyQubo
      aes_addroundkey_qubo_global_nonnegative
  exact qubo_shared_pair_global_nonnegative (n:=640) (a:=(byteAux*16+256)) (b:=128) _ _
    (qubo_shared_pair_global_nonnegative (n:=640) (a:=(byteAux*16)) (b:=256) _ _ hsub hmix)
    hadd z


theorem aes_variable_aux_normal_round_qubo_eval_bytes (states : Fin 5 → AesState)
    (subAux : Assignment (byteAux*16)) (mixAux : Assignment 256) (addAux : Assignment 128) :
    (aesVariableAuxNormalRoundLogicalQubo byte).eval (joinAssignment (aesNormalRoundLogicalAssignment states)
      (joinAssignment (joinAssignment subAux mixAux) addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment (states 0))
            (aesRectLsbAssignment (states 3))) subAux) +
        (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment (aesShiftRowsReference (states 3)))
            (aesRectLsbAssignment (states 4))) mixAux) +
        aesAddRoundKeyQubo.eval
          (joinAssignment (joinAssignment (joinAssignment (aesRectLsbAssignment (states 4))
            (aesRectLsbAssignment (states 1))) (aesRectLsbAssignment (states 2))) addAux) := by
  simpa only [aesNormalRoundLogicalAssignment,aes_round_state_slice_pack,
    aes_rect_lsb_shift_rows] using (aes_variable_aux_normal_round_qubo_eval byte)
      (aesNormalRoundLogicalAssignment states) subAux mixAux addAux

theorem aes_variable_aux_normal_round_qubo_encodes_constraints :
    Encodes
      (fun (states : Fin 5 → AesState) (aux : Assignment ((byteAux*16+256)+128)) =>
        (aesVariableAuxNormalRoundLogicalQubo byte).eval
          (joinAssignment (aesNormalRoundLogicalAssignment states) aux))
      (fun states =>
        (states 3=aesSubBytesReference (states 0) ∧
          states 4=aesMixColumnsStateReference (aesShiftRowsReference (states 3))) ∧
            states 2=aesAddRoundKeyReference (states 4) (states 1)) := by
  let es : (Fin 5 → AesState) → Assignment (byteAux*16) → Int := fun states aux =>
    (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval (joinAssignment
      (joinAssignment (aesRectLsbAssignment (states 0)) (aesRectLsbAssignment (states 3))) aux)
  let em : (Fin 5 → AesState) → Assignment 256 → Int := fun states aux =>
    (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo).eval (joinAssignment
      (joinAssignment (aesRectLsbAssignment (aesShiftRowsReference (states 3)))
        (aesRectLsbAssignment (states 4))) aux)
  let ea : (Fin 5 → AesState) → Assignment 128 → Int := fun states aux =>
    aesAddRoundKeyQubo.eval (joinAssignment (joinAssignment
      (joinAssignment (aesRectLsbAssignment (states 4)) (aesRectLsbAssignment (states 1)))
        (aesRectLsbAssignment (states 2))) aux)
  have hs : Encodes es (fun states => states 3=aesSubBytesReference (states 0)) :=
    ⟨fun states aux => (aes_variable_aux_sbox_layer_encodes byte).nonnegative
      (states 0,states 3) aux,
      fun states => (aes_variable_aux_sbox_layer_encodes byte).zero_iff
        (states 0,states 3)⟩
  have hm : Encodes em (fun states =>
      states 4=aesMixColumnsStateReference (aesShiftRowsReference (states 3))) :=
    ⟨fun states aux => aes_mixcolumns_forward_layer_qubo_encodes.nonnegative
      (aesShiftRowsReference (states 3),states 4) aux,
      fun states => aes_mixcolumns_forward_layer_qubo_encodes.zero_iff
        (aesShiftRowsReference (states 3),states 4)⟩
  have ha : Encodes ea (fun states =>
      states 2=aesAddRoundKeyReference (states 4) (states 1)) :=
    ⟨fun states aux => aes_addroundkey_qubo_encodes_bytes.nonnegative
      (states 4,states 1,states 2) aux,
      fun states => aes_addroundkey_qubo_encodes_bytes.zero_iff
        (states 4,states 1,states 2)⟩
  have hsum := encodes_sum (encodes_sum hs hm) ha
  refine ⟨fun _ _ => (aes_variable_aux_normal_round_qubo_global_nonnegative byte) _,?_⟩
  intro states
  constructor
  · rintro ⟨aux,hz⟩
    let sm : Assignment (byteAux*16+256) := fun i => aux (inputIndex (byteAux*16+256) 128 i)
    let s : Assignment (byteAux*16) := fun i => sm (inputIndex (byteAux*16) 256 i)
    let m : Assignment 256 := fun i => sm (auxIndex (byteAux*16) 256 i)
    let a : Assignment 128 := fun i => aux (auxIndex (byteAux*16+256) 128 i)
    have hsm : joinAssignment s m=sm := join_assignment_split (byteAux*16) 256 sm
    have haux : joinAssignment (joinAssignment s m) a=aux := by
      rw [hsm]
      exact join_assignment_split (byteAux*16+256) 128 aux
    rw [←haux,aes_variable_aux_normal_round_qubo_eval_bytes] at hz
    apply (hsum.zero_iff states).mp
    exact ⟨((s,m),a),hz⟩
  · intro hr
    obtain ⟨⟨⟨s,m⟩,a⟩,hz⟩ := (hsum.zero_iff states).mpr hr
    refine ⟨joinAssignment (joinAssignment s m) a,?_⟩
    rw [aes_variable_aux_normal_round_qubo_eval_bytes]
    exact hz


theorem aes_variable_aux_normal_round_constraints_iff_reference (input key output : AesState) :
    (∃ (sub mixed : AesState) (aux : Assignment ((byteAux*16+256)+128)), (aesVariableAuxNormalRoundLogicalQubo byte).eval
      (joinAssignment (aesNormalRoundLogicalAssignment
        (aesNormalRoundConstraintStates input key output sub mixed)) aux)=0) ↔
          output=aesNormalRoundReference input key := by
  constructor
  · rintro ⟨sub,mixed,aux,hz⟩
    have h := ((aes_variable_aux_normal_round_qubo_encodes_constraints byte).zero_iff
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
    have hz := ((aes_variable_aux_normal_round_qubo_encodes_constraints byte).zero_iff
      (aesNormalRoundConstraintStates input key output sub mixed)).mpr
        (by
          change (sub=aesSubBytesReference input ∧
            mixed=aesMixColumnsStateReference (aesShiftRowsReference sub)) ∧
              output=aesAddRoundKeyReference mixed key
          exact hc)
    obtain ⟨aux,ha⟩ := hz
    exact ⟨sub,mixed,aux,ha⟩

theorem aes_variable_aux_normal_round_canonical_witness (input key : AesState) :
    ∃ aux : Assignment ((byteAux*16+256)+128), (aesVariableAuxNormalRoundLogicalQubo byte).eval (joinAssignment
      (aesNormalRoundLogicalAssignment (aesNormalRoundConstraintStates input key
        (aesNormalRoundReference input key) (aesSubBytesReference input)
        (aesMixColumnsStateReference (aesShiftRowsReference (aesSubBytesReference input)))))
      aux)=0 := by
  apply ((aes_variable_aux_normal_round_qubo_encodes_constraints byte).zero_iff _).mpr
  simp only [aesNormalRoundConstraintStates]
  exact ⟨⟨rfl,rfl⟩,rfl⟩

end CryptoQUBO
