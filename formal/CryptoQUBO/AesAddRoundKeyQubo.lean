module
public import CryptoQUBO.QuboRowEncoding
public import CryptoQUBO.AesCipherBits
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesAddRoundKeyRowInput (row : Fin 128) (j : Fin 2) : Fin 256 :=
  if j.val=0 then inputIndex 128 128 row else auxIndex 128 128 row

theorem aes_addroundkey_row_apply (input key : Assignment 128) :
    quboRowApply aesAddRoundKeyRowInput (joinAssignment input key)=
      (fun i => Bool.xor (input i) (key i)) := by
  funext i
  change Bool.xor (joinAssignment input key (aesAddRoundKeyRowInput i 0))
    (Bool.xor (joinAssignment input key (aesAddRoundKeyRowInput i 1)) false)=_
  simp [aesAddRoundKeyRowInput,joinAssignment_input,joinAssignment_aux]

theorem aes_rect_lsb_add_round_key (input key : AesState) :
    aesRectLsbAssignment (aesAddRoundKeyReference input key)=
      (fun i => Bool.xor (aesRectLsbAssignment input i) (aesRectLsbAssignment key i)) := by
  funext i
  exact aes_lsb_assignment_xor
    (input (aesRectColumn (n:=4) i) (aesRectRow (n:=4) i))
    (key (aesRectColumn (n:=4) i) (aesRectRow (n:=4) i))
    (aesRectBit (n:=4) i)

def aesAddRoundKeyQubo : Quadratic 512 :=
  quboRowQubo aesAddRoundKeyRowInput

theorem aes_addroundkey_qubo_encodes_bits :
    Encodes
      (fun (states : Assignment 128 × Assignment 128 × Assignment 128)
        (s : Assignment 128) => aesAddRoundKeyQubo.eval
          (joinAssignment (joinAssignment (joinAssignment states.1 states.2.1) states.2.2) s))
      (fun states => states.2.2=(fun i => Bool.xor (states.1 i) (states.2.1 i))) := by
  have he := qubo_row_qubo_encodes aesAddRoundKeyRowInput
  refine ⟨fun states s => he.nonnegative
    (joinAssignment states.1 states.2.1,states.2.2) s,?_⟩
  intro states
  have hz := he.zero_iff (joinAssignment states.1 states.2.1,states.2.2)
  dsimp only at hz
  rw [aes_addroundkey_row_apply] at hz
  exact hz

theorem aes_addroundkey_qubo_encodes_bytes :
    Encodes
      (fun (states : AesState × AesState × AesState) (s : Assignment 128) =>
        aesAddRoundKeyQubo.eval (joinAssignment
          (joinAssignment (joinAssignment (aesRectLsbAssignment states.1)
            (aesRectLsbAssignment states.2.1)) (aesRectLsbAssignment states.2.2)) s))
      (fun states => states.2.2=aesAddRoundKeyReference states.1 states.2.1) := by
  refine ⟨fun states s => aes_addroundkey_qubo_encodes_bits.nonnegative
    (aesRectLsbAssignment states.1,aesRectLsbAssignment states.2.1,
      aesRectLsbAssignment states.2.2) s,?_⟩
  intro states
  have hz := aes_addroundkey_qubo_encodes_bits.zero_iff
    (aesRectLsbAssignment states.1,aesRectLsbAssignment states.2.1,
      aesRectLsbAssignment states.2.2)
  dsimp only at hz
  rw [←aes_rect_lsb_add_round_key] at hz
  constructor
  · intro h
    exact aes_rect_assignment_injective 4 (hz.mp h)
  · intro h
    apply hz.mpr
    rw [h]

theorem aes_addroundkey_qubo_global_nonnegative (z : Assignment 512) :
    0≤aesAddRoundKeyQubo.eval z :=
  qubo_row_qubo_global_nonnegative aesAddRoundKeyRowInput z

end CryptoQUBO
