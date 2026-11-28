module
public import CryptoQUBO.AesGenericLastRoundQubo
public import CryptoQUBO.AesVariableAuxInverseByteCertificate
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)

def aesSourceInverseLastRoundSubWires (i : Fin 256) : Fin 512 :=
  if hi : i.val<128 then ⟨384+i.val,by omega⟩
  else ⟨i.val-128,by have h := i.isLt; omega⟩

def aesSourceInverseLastRoundAddWires (i : Fin 384) : Fin 512 :=
  if hi : i.val<128 then ⟨256+i.val,by omega⟩
  else if hk : i.val<256 then ⟨i.val,by omega⟩
  else ⟨384+(aesShiftRowsBitIndex ⟨i.val-256,by have h := i.isLt; omega⟩).val,
    by have h := (aesShiftRowsBitIndex ⟨i.val-256,by have h := i.isLt; omega⟩).isLt; omega⟩

theorem aes_source_inverse_last_round_sub_wires (input key output sub : Assignment 128) :
    (fun i => joinAssignment (aesRoundExternalBits input key output) sub
      (aesSourceInverseLastRoundSubWires i))=joinAssignment sub input := by
  funext i
  by_cases hi : i.val<128
  · have h384 : ¬384+i.val<384 := by omega
    simp only [aesSourceInverseLastRoundSubWires,joinAssignment,Fin.val_mk,
      dite_eq_left hi,dite_eq_right h384,Nat.add_sub_cancel_left]
  · have h128 : i.val-128<128 := by have h := i.isLt; omega
    have h256 : i.val-128<256 := by omega
    have h384 : i.val-128<384 := by omega
    simp only [aesSourceInverseLastRoundSubWires,aesRoundExternalBits,
      joinAssignment,Fin.val_mk,dite_eq_right hi,dite_eq_left h384,
      dite_eq_left h256,dite_eq_left h128]

theorem aes_source_inverse_last_round_add_wires (input key output sub : Assignment 128) :
    (fun i => joinAssignment (aesRoundExternalBits input key output) sub
      (aesSourceInverseLastRoundAddWires i))=
        joinAssignment (joinAssignment output key) (aesShiftRowsLsb sub) := by
  funext i
  by_cases hi : i.val<128
  · have h384 : 256+i.val<384 := by omega
    have h256 : ¬256+i.val<256 := by omega
    have hk : i.val<256 := by omega
    simp only [aesSourceInverseLastRoundAddWires,aesRoundExternalBits,
      joinAssignment,Fin.val_mk,dite_eq_left hi,dite_eq_left hk,
      dite_eq_left h384,dite_eq_right h256,Nat.add_sub_cancel_left]
  · by_cases hk : i.val<256
    · have h384 : i.val<384 := i.isLt
      simp only [aesSourceInverseLastRoundAddWires,aesRoundExternalBits,
        joinAssignment,Fin.val_mk,dite_eq_right hi,dite_eq_left hk,dite_eq_left h384]
    · have h384 : ¬384+(aesShiftRowsBitIndex ⟨i.val-256,by have h := i.isLt; omega⟩).val<384 := by omega
      simp only [aesSourceInverseLastRoundAddWires,joinAssignment,Fin.val_mk,
        dite_eq_right hi,dite_eq_right hk,dite_eq_right h384,
        Nat.add_sub_cancel_left,aesShiftRowsLsb]

def aesSourceInverseLastRoundSubLift : Quadratic (512+byteAux*16) :=
  quboLiftQubo (a:=(byteAux*16)) aesSourceInverseLastRoundSubWires
    (aesSboxLayerQubo (a:=byteAux) byte.qubo)

def aesSourceInverseLastRoundAddLift : Quadratic (512+128) :=
  quboLiftQubo (a:=128) aesSourceInverseLastRoundAddWires aesAddRoundKeyQubo

def aesSourceInverseLastRoundLogicalQubo : Quadratic (512+(byteAux*16+128)) :=
  quboSharedPair (n:=512) (a:=(byteAux*16)) (b:=128)
    (aesSourceInverseLastRoundSubLift byte) aesSourceInverseLastRoundAddLift

theorem aes_source_inverse_last_round_qubo_eval (input key output sub : Assignment 128)
    (subAux : Assignment (byteAux*16)) (addAux : Assignment 128) :
    (aesSourceInverseLastRoundLogicalQubo byte).eval (joinAssignment
      (joinAssignment (aesRoundExternalBits input key output) sub)
      (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment sub input) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment output key) (aesShiftRowsLsb sub)) addAux) := by
  rw [aesSourceInverseLastRoundLogicalQubo,qubo_shared_pair_eval,
    aesSourceInverseLastRoundSubLift,aesSourceInverseLastRoundAddLift,
    qubo_lift_qubo_eval,qubo_lift_qubo_eval,
    aes_source_inverse_last_round_sub_wires,aes_source_inverse_last_round_add_wires]

theorem aes_source_inverse_last_round_qubo_global_nonnegative (z : Assignment (512+(byteAux*16+128))) :
    0≤(aesSourceInverseLastRoundLogicalQubo byte).eval z :=
  qubo_shared_pair_global_nonnegative (n:=512) (a:=(byteAux*16)) (b:=128) _ _
    (qubo_lift_qubo_global_nonnegative (a:=(byteAux*16)) aesSourceInverseLastRoundSubWires
      (aesSboxLayerQubo (a:=byteAux) byte.qubo)
      (aes_variable_aux_inverse_sbox_layer_nonnegative byte))
    (qubo_lift_qubo_global_nonnegative (a:=128) aesSourceInverseLastRoundAddWires
      aesAddRoundKeyQubo aes_addroundkey_qubo_global_nonnegative) z

theorem aes_source_inverse_last_round_qubo_eval_bytes
    (states : (AesState × AesState × AesState) × AesState)
    (subAux : Assignment (byteAux*16)) (addAux : Assignment 128) :
    (aesSourceInverseLastRoundLogicalQubo byte).eval
      (joinAssignment (aesLastRoundLogicalAssignment states) (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment states.2)
            (aesRectLsbAssignment states.1.1)) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.2.2)
            (aesRectLsbAssignment states.1.2.1))
            (aesRectLsbAssignment (aesShiftRowsReference states.2))) addAux) := by
  exact ((aes_source_inverse_last_round_qubo_eval byte) (aesRectLsbAssignment states.1.1)
    (aesRectLsbAssignment states.1.2.1) (aesRectLsbAssignment states.1.2.2)
    (aesRectLsbAssignment states.2) subAux addAux).trans (by rw [aes_rect_lsb_shift_rows])

theorem aes_source_inverse_last_round_qubo_encodes_constraints :
    Encodes
      (fun (states : (AesState × AesState × AesState) × AesState)
        (aux : Assignment (byteAux*16+128)) => (aesSourceInverseLastRoundLogicalQubo byte).eval
          (joinAssignment (aesLastRoundLogicalAssignment states) aux))
      (fun states => states.1.1=aesInverseSubBytesReference states.2 ∧
        aesShiftRowsReference states.2=aesAddRoundKeyReference states.1.2.2 states.1.2.1) := by
  let es : ((AesState × AesState × AesState) × AesState) → Assignment (byteAux*16) → Int :=
    fun states aux => (aesSboxLayerQubo (a:=byteAux) byte.qubo).eval
      (joinAssignment (joinAssignment (aesRectLsbAssignment states.2)
        (aesRectLsbAssignment states.1.1)) aux)
  let ea : ((AesState × AesState × AesState) × AesState) → Assignment 128 → Int :=
    fun states aux => aesAddRoundKeyQubo.eval (joinAssignment
      (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.2.2)
        (aesRectLsbAssignment states.1.2.1)) (aesRectLsbAssignment (aesShiftRowsReference states.2))) aux)
  have hs : Encodes es (fun states => states.1.1=aesInverseSubBytesReference states.2) :=
    ⟨fun states aux => (aes_variable_aux_inverse_sbox_layer_encodes byte).nonnegative
      (states.2,states.1.1) aux,
      fun states => (aes_variable_aux_inverse_sbox_layer_encodes byte).zero_iff (states.2,states.1.1)⟩
  have ha : Encodes ea (fun states =>
      aesShiftRowsReference states.2=aesAddRoundKeyReference states.1.2.2 states.1.2.1) :=
    ⟨fun states aux => aes_addroundkey_qubo_encodes_bytes.nonnegative
      (states.1.2.2,states.1.2.1,aesShiftRowsReference states.2) aux,
      fun states => aes_addroundkey_qubo_encodes_bytes.zero_iff
        (states.1.2.2,states.1.2.1,aesShiftRowsReference states.2)⟩
  have hsum := encodes_sum hs ha
  refine ⟨fun _ _ => (aes_source_inverse_last_round_qubo_global_nonnegative byte) _,?_⟩
  intro states
  constructor
  · rintro ⟨aux,hz⟩
    let s : Assignment (byteAux*16) := fun i => aux (inputIndex (byteAux*16) 128 i)
    let a : Assignment 128 := fun i => aux (auxIndex (byteAux*16) 128 i)
    have hp : joinAssignment s a=aux := join_assignment_split (byteAux*16) 128 aux
    rw [←hp,aes_source_inverse_last_round_qubo_eval_bytes] at hz
    exact (hsum.zero_iff states).mp ⟨(s,a),hz⟩
  · intro hr
    obtain ⟨⟨s,a⟩,hz⟩ := (hsum.zero_iff states).mpr hr
    refine ⟨joinAssignment s a,?_⟩
    rw [aes_source_inverse_last_round_qubo_eval_bytes]
    exact hz

theorem aes_source_inverse_last_round_constraints_iff_forward
    (states : (AesState × AesState × AesState) × AesState) :
    (states.1.1=aesInverseSubBytesReference states.2 ∧
      aesShiftRowsReference states.2=aesAddRoundKeyReference states.1.2.2 states.1.2.1) ↔
    (states.2=aesSubBytesReference states.1.1 ∧
      states.1.2.2=aesAddRoundKeyReference (aesShiftRowsReference states.2) states.1.2.1) := by
  constructor
  · rintro ⟨hs,ha⟩
    constructor
    · rw [hs,aes_subbytes_inverse_reference]
    · rw [ha,aes_add_round_key_twice]
  · rintro ⟨hs,ha⟩
    constructor
    · rw [hs,aes_inverse_subbytes_reference]
    · rw [ha,aes_add_round_key_twice]

theorem aes_source_inverse_last_round_qubo_encodes_forward_constraints :
    Encodes
      (fun (states : (AesState × AesState × AesState) × AesState)
        (aux : Assignment (byteAux*16+128)) => (aesSourceInverseLastRoundLogicalQubo byte).eval
          (joinAssignment (aesLastRoundLogicalAssignment states) aux))
      (fun states => states.2=aesSubBytesReference states.1.1 ∧
        states.1.2.2=aesAddRoundKeyReference (aesShiftRowsReference states.2) states.1.2.1) :=
  ⟨(aes_source_inverse_last_round_qubo_encodes_constraints byte).nonnegative,
    fun states => ((aes_source_inverse_last_round_qubo_encodes_constraints byte).zero_iff states).trans
      (aes_source_inverse_last_round_constraints_iff_forward states)⟩

end CryptoQUBO
