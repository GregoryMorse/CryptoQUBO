module
public import CryptoQUBO.AesGenericLastRoundQubo
public import CryptoQUBO.AesVariableAuxByteCertificate
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxByteCertificate byteAux)

def aesVariableAuxLastRoundSubLift : Quadratic (512+byteAux*16) :=
  quboLiftQubo (a:=(byteAux*16)) aesLastRoundSubWires
    (aesSboxLayerQubo (a:=byteAux) byte.qubo)

def aesVariableAuxLastRoundLogicalQubo : Quadratic (512+(byteAux*16+128)) :=
  quboSharedPair (n:=512) (a:=(byteAux*16)) (b:=128)
    (aesVariableAuxLastRoundSubLift byte) aesLastRoundAddLift

theorem aes_variable_aux_last_round_qubo_eval (input key output sub : Assignment 128)
    (subAux : Assignment (byteAux*16)) (addAux : Assignment 128) :
    (aesVariableAuxLastRoundLogicalQubo byte).eval (joinAssignment
      (joinAssignment (aesRoundExternalBits input key output) sub)
      (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment input sub) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment (aesShiftRowsLsb sub) key) output) addAux) := by
  rw [aesVariableAuxLastRoundLogicalQubo,qubo_shared_pair_eval,
    aesVariableAuxLastRoundSubLift,aesLastRoundAddLift,
    qubo_lift_qubo_eval,qubo_lift_qubo_eval,
    aes_last_round_sub_wires,aes_last_round_add_wires]

theorem aes_variable_aux_last_round_qubo_global_nonnegative (z : Assignment (512+(byteAux*16+128))) :
    0≤(aesVariableAuxLastRoundLogicalQubo byte).eval z :=
  qubo_shared_pair_global_nonnegative (n:=512) (a:=(byteAux*16)) (b:=128) _ _
    (qubo_lift_qubo_global_nonnegative (a:=(byteAux*16)) aesLastRoundSubWires
      (aesSboxLayerQubo (a:=byteAux) byte.qubo)
      (aes_variable_aux_sbox_layer_nonnegative byte))
    (qubo_lift_qubo_global_nonnegative (a:=128) aesLastRoundAddWires
      aesAddRoundKeyQubo aes_addroundkey_qubo_global_nonnegative) z

theorem aes_variable_aux_last_round_qubo_eval_bytes
    (states : (AesState × AesState × AesState) × AesState)
    (subAux : Assignment (byteAux*16)) (addAux : Assignment 128) :
    (aesVariableAuxLastRoundLogicalQubo byte).eval
      (joinAssignment (aesLastRoundLogicalAssignment states)
        (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.1)
            (aesRectLsbAssignment states.2)) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment
            (aesRectLsbAssignment (aesShiftRowsReference states.2))
            (aesRectLsbAssignment states.1.2.1))
            (aesRectLsbAssignment states.1.2.2)) addAux) := by
  exact ((aes_variable_aux_last_round_qubo_eval byte) (aesRectLsbAssignment states.1.1)
    (aesRectLsbAssignment states.1.2.1) (aesRectLsbAssignment states.1.2.2)
    (aesRectLsbAssignment states.2) subAux addAux).trans
      (by rw [aes_rect_lsb_shift_rows])

theorem aes_variable_aux_last_round_qubo_encodes_constraints :
    Encodes
      (fun (states : (AesState × AesState × AesState) × AesState)
        (aux : Assignment (byteAux*16+128)) => (aesVariableAuxLastRoundLogicalQubo byte).eval
          (joinAssignment (aesLastRoundLogicalAssignment states) aux))
      (fun states => states.2=aesSubBytesReference states.1.1 ∧
        states.1.2.2=aesAddRoundKeyReference
          (aesShiftRowsReference states.2) states.1.2.1) := by
  let es : ((AesState × AesState × AesState) × AesState) → Assignment (byteAux*16) → Int :=
    fun states aux => (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
      (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.1)
        (aesRectLsbAssignment states.2)) aux)
  let ea : ((AesState × AesState × AesState) × AesState) → Assignment 128 → Int :=
    fun states aux => aesAddRoundKeyQubo.eval (joinAssignment
      (joinAssignment (joinAssignment (aesRectLsbAssignment (aesShiftRowsReference states.2))
        (aesRectLsbAssignment states.1.2.1)) (aesRectLsbAssignment states.1.2.2)) aux)
  have hs : Encodes es (fun states => states.2=aesSubBytesReference states.1.1) :=
    ⟨fun states aux => (aes_variable_aux_sbox_layer_encodes byte).nonnegative
      (states.1.1,states.2) aux,
      fun states => (aes_variable_aux_sbox_layer_encodes byte).zero_iff
        (states.1.1,states.2)⟩
  have ha : Encodes ea (fun states => states.1.2.2=aesAddRoundKeyReference
      (aesShiftRowsReference states.2) states.1.2.1) :=
    ⟨fun states aux => aes_addroundkey_qubo_encodes_bytes.nonnegative
      (aesShiftRowsReference states.2,states.1.2.1,states.1.2.2) aux,
      fun states => aes_addroundkey_qubo_encodes_bytes.zero_iff
        (aesShiftRowsReference states.2,states.1.2.1,states.1.2.2)⟩
  have hsum := encodes_sum hs ha
  refine ⟨fun _ _ => (aes_variable_aux_last_round_qubo_global_nonnegative byte) _,?_⟩
  intro states
  constructor
  · rintro ⟨aux,hz⟩
    let s : Assignment (byteAux*16) := fun i => aux (inputIndex (byteAux*16) 128 i)
    let a : Assignment 128 := fun i => aux (auxIndex (byteAux*16) 128 i)
    have hp : joinAssignment s a=aux := join_assignment_split (byteAux*16) 128 aux
    rw [←hp,aes_variable_aux_last_round_qubo_eval_bytes] at hz
    exact (hsum.zero_iff states).mp ⟨(s,a),hz⟩
  · intro hr
    obtain ⟨⟨s,a⟩,hz⟩ := (hsum.zero_iff states).mpr hr
    refine ⟨joinAssignment s a,?_⟩
    rw [aes_variable_aux_last_round_qubo_eval_bytes]
    exact hz

end CryptoQUBO
