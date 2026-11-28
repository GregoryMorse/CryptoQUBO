module
public import CryptoQUBO.AesGenericLastRoundQubo
public import CryptoQUBO.AesTowerForwardByteCertificate
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def aesTowerLastRoundSubLift : Quadratic 2016 :=
  quboLiftQubo (a:=1504) aesLastRoundSubWires
    (aesSboxLayerQubo (a:=94) byte.qubo)

def aesTowerLastRoundQubo : Quadratic 2144 :=
  quboSharedPair (n:=512) (a:=1504) (b:=128)
    (aesTowerLastRoundSubLift byte) aesLastRoundAddLift

theorem aes_tower_last_round_qubo_eval (input key output sub : Assignment 128)
    (subAux : Assignment 1504) (addAux : Assignment 128) :
    (aesTowerLastRoundQubo byte).eval (joinAssignment
      (joinAssignment (aesRoundExternalBits input key output) sub)
      (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=94) byte.qubo).eval
          (joinAssignment (joinAssignment input sub) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment (aesShiftRowsLsb sub) key) output) addAux) := by
  rw [aesTowerLastRoundQubo,qubo_shared_pair_eval,
    aesTowerLastRoundSubLift,aesLastRoundAddLift,
    qubo_lift_qubo_eval,qubo_lift_qubo_eval,
    aes_last_round_sub_wires,aes_last_round_add_wires]

theorem aes_tower_last_round_qubo_global_nonnegative (z : Assignment 2144) :
    0≤(aesTowerLastRoundQubo byte).eval z :=
  qubo_shared_pair_global_nonnegative (n:=512) (a:=1504) (b:=128) _ _
    (qubo_lift_qubo_global_nonnegative (a:=1504) aesLastRoundSubWires
      (aesSboxLayerQubo (a:=94) byte.qubo)
      (aes_tower_source_sbox_layer_nonnegative byte))
    (qubo_lift_qubo_global_nonnegative (a:=128) aesLastRoundAddWires
      aesAddRoundKeyQubo aes_addroundkey_qubo_global_nonnegative) z

theorem aes_tower_last_round_qubo_eval_bytes
    (states : (AesState × AesState × AesState) × AesState)
    (subAux : Assignment 1504) (addAux : Assignment 128) :
    (aesTowerLastRoundQubo byte).eval
      (joinAssignment (aesLastRoundLogicalAssignment states)
        (joinAssignment subAux addAux)) =
        (aesSboxLayerQubo (a:=94) byte.qubo).eval
          (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.1)
            (aesRectLsbAssignment states.2)) subAux) +
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment
            (aesRectLsbAssignment (aesShiftRowsReference states.2))
            (aesRectLsbAssignment states.1.2.1))
            (aesRectLsbAssignment states.1.2.2)) addAux) := by
  exact ((aes_tower_last_round_qubo_eval byte) (aesRectLsbAssignment states.1.1)
    (aesRectLsbAssignment states.1.2.1) (aesRectLsbAssignment states.1.2.2)
    (aesRectLsbAssignment states.2) subAux addAux).trans
      (by rw [aes_rect_lsb_shift_rows])

theorem aes_tower_last_round_qubo_encodes_constraints :
    Encodes
      (fun (states : (AesState × AesState × AesState) × AesState)
        (aux : Assignment 1632) => (aesTowerLastRoundQubo byte).eval
          (joinAssignment (aesLastRoundLogicalAssignment states) aux))
      (fun states => states.2=aesSubBytesReference states.1.1 ∧
        states.1.2.2=aesAddRoundKeyReference
          (aesShiftRowsReference states.2) states.1.2.1) := by
  let es : ((AesState × AesState × AesState) × AesState) → Assignment 1504 → Int :=
    fun states aux => (aesSboxLayerQubo (a:=94) byte.qubo).eval
      (joinAssignment (joinAssignment (aesRectLsbAssignment states.1.1)
        (aesRectLsbAssignment states.2)) aux)
  let ea : ((AesState × AesState × AesState) × AesState) → Assignment 128 → Int :=
    fun states aux => aesAddRoundKeyQubo.eval (joinAssignment
      (joinAssignment (joinAssignment (aesRectLsbAssignment (aesShiftRowsReference states.2))
        (aesRectLsbAssignment states.1.2.1)) (aesRectLsbAssignment states.1.2.2)) aux)
  have hs : Encodes es (fun states => states.2=aesSubBytesReference states.1.1) :=
    ⟨fun states aux => (aes_tower_source_sbox_layer_qubo_encodes byte).nonnegative
      (states.1.1,states.2) aux,
      fun states => (aes_tower_source_sbox_layer_qubo_encodes byte).zero_iff
        (states.1.1,states.2)⟩
  have ha : Encodes ea (fun states => states.1.2.2=aesAddRoundKeyReference
      (aesShiftRowsReference states.2) states.1.2.1) :=
    ⟨fun states aux => aes_addroundkey_qubo_encodes_bytes.nonnegative
      (aesShiftRowsReference states.2,states.1.2.1,states.1.2.2) aux,
      fun states => aes_addroundkey_qubo_encodes_bytes.zero_iff
        (aesShiftRowsReference states.2,states.1.2.1,states.1.2.2)⟩
  have hsum := encodes_sum hs ha
  refine ⟨fun _ _ => (aes_tower_last_round_qubo_global_nonnegative byte) _,?_⟩
  intro states
  constructor
  · rintro ⟨aux,hz⟩
    let s : Assignment 1504 := fun i => aux (inputIndex 1504 128 i)
    let a : Assignment 128 := fun i => aux (auxIndex 1504 128 i)
    have hp : joinAssignment s a=aux := join_assignment_split 1504 128 aux
    rw [←hp,aes_tower_last_round_qubo_eval_bytes] at hz
    exact (hsum.zero_iff states).mp ⟨(s,a),hz⟩
  · intro hr
    obtain ⟨⟨s,a⟩,hz⟩ := (hsum.zero_iff states).mpr hr
    refine ⟨joinAssignment s a,?_⟩
    rw [aes_tower_last_round_qubo_eval_bytes]
    exact hz

theorem aes_tower_last_round_flat_assignment_assoc (external : Assignment 384)
    (sub : Assignment 128) (aux : Assignment 1632) :
    joinAssignment (joinAssignment external sub) aux =
      joinAssignment external (joinAssignment sub aux) := by
  funext i
  exact join_assignment_assoc_at external sub aux i

theorem aes_tower_last_round_flat_zero_iff_constraints (input key output : AesState) :
    (∃ aux : Assignment 1760, (aesTowerLastRoundQubo byte).eval
      (joinAssignment (aesRoundExternalAssignment input key output) aux)=0) ↔
        (∃ (sub : AesState) (aux : Assignment 1632),
          (aesTowerLastRoundQubo byte).eval
            (joinAssignment (aesLastRoundLogicalAssignment ((input,key,output),sub)) aux)=0) := by
  constructor
  · rintro ⟨flatAux,hz⟩
    let subBits : Assignment 128 := fun i => flatAux (inputIndex 128 1632 i)
    let compAux : Assignment 1632 := fun i => flatAux (auxIndex 128 1632 i)
    let sub : AesState := aesRectLsbDecode (n:=4) subBits
    have hsub : aesRectLsbAssignment sub=subBits := aes_rect_assignment_decode (n:=4) subBits
    have hflat : joinAssignment subBits compAux=flatAux :=
      join_assignment_split 128 1632 flatAux
    refine ⟨sub,compAux,?_⟩
    change (aesTowerLastRoundQubo byte).eval (joinAssignment
      (joinAssignment (aesRoundExternalAssignment input key output)
        (aesRectLsbAssignment sub)) compAux)=0
    rw [hsub,aes_tower_last_round_flat_assignment_assoc,hflat]
    exact hz
  · rintro ⟨sub,compAux,hz⟩
    refine ⟨joinAssignment (aesRectLsbAssignment sub) compAux,?_⟩
    rw [←aes_tower_last_round_flat_assignment_assoc]
    exact hz

theorem aes_tower_last_round_flat_encodes_bytes :
    Encodes
      (fun (triple : AesState × AesState × AesState) (aux : Assignment 1760) =>
        (aesTowerLastRoundQubo byte).eval
          (joinAssignment (aesRoundExternalAssignment triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesLastRoundReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_tower_last_round_qubo_global_nonnegative byte) _,?_⟩
  intro triple
  rw [aes_tower_last_round_flat_zero_iff_constraints]
  constructor
  · rintro ⟨sub,aux,hz⟩
    have hc := ((aes_tower_last_round_qubo_encodes_constraints byte).zero_iff (triple,sub)).mp
      ⟨aux,hz⟩
    obtain ⟨hs,ha⟩ := hc
    rw [hs] at ha
    exact ha
  · intro h
    let sub := aesSubBytesReference triple.1
    have hc : sub=aesSubBytesReference triple.1 ∧
        triple.2.2=aesAddRoundKeyReference (aesShiftRowsReference sub) triple.2.1 :=
      ⟨rfl,h⟩
    obtain ⟨aux,hz⟩ :=
      ((aes_tower_last_round_qubo_encodes_constraints byte).zero_iff (triple,sub)).mpr hc
    exact ⟨sub,aux,hz⟩

theorem aes_tower_last_round_flat_encodes_bits :
    Encodes
      (fun (triple : Assignment 128 × Assignment 128 × Assignment 128)
        (aux : Assignment 1760) => (aesTowerLastRoundQubo byte).eval
          (joinAssignment (aesRoundExternalBits triple.1 triple.2.1 triple.2.2) aux))
      (fun triple => triple.2.2=aesLastRoundLsbReference triple.1 triple.2.1) := by
  refine ⟨fun _ _ => (aes_tower_last_round_qubo_global_nonnegative byte) _,?_⟩
  intro triple
  have h := (aes_tower_last_round_flat_encodes_bytes byte).zero_iff
    (aesRectLsbDecode (n:=4) triple.1,aesRectLsbDecode (n:=4) triple.2.1,
      aesRectLsbDecode (n:=4) triple.2.2)
  simpa only [aes_round_external_assignment_decode,aes_last_round_lsb_graph] using h

theorem aes_tower_last_round_flat_zero_iff_inverse (input key output : Assignment 128) :
    (∃ aux : Assignment 1760, (aesTowerLastRoundQubo byte).eval
      (joinAssignment (aesRoundExternalBits input key output) aux)=0) ↔
        aesInverseLastRoundLsbReference output key=input := by
  rw [(aes_tower_last_round_flat_encodes_bits byte).zero_iff (input,key,output)]
  change (output=aesLastRoundLsbReference input key) ↔
    aesInverseLastRoundLsbReference output key=input
  constructor
  · intro h
    rw [h,aes_inverse_last_round_lsb_reference]
  · intro h
    have he := congrArg (fun state => aesLastRoundLsbReference state key) h
    simpa only [aes_last_round_inverse_lsb_reference] using he

theorem aes_tower_last_round_flat_witness (input key : Assignment 128) :
    ∃ aux : Assignment 1760, (aesTowerLastRoundQubo byte).eval
      (joinAssignment (aesRoundExternalBits input key (aesLastRoundLsbReference input key))
        aux)=0 :=
  ((aes_tower_last_round_flat_encodes_bits byte).zero_iff
    (input,key,aesLastRoundLsbReference input key)).mpr rfl

end CryptoQUBO
