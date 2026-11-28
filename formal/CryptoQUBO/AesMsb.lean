module
public import CryptoQUBO.AesReference
public import CryptoQUBO.Registers
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO

def aesMsbAssignment (a : AesByte) : Assignment 8 :=
  fun i => a.val.testBit (7-i.val)


def aesBlockByte (block : Fin 8) (i : Fin 32) : AesByte :=
  ⟨block.val*32+i.val,by have hb := block.isLt; have hi := i.isLt; omega⟩

def aesMsbDecode (x : Assignment 8) : Nat :=
  (List.ofFn (fun i => if x i then 2^(7-i.val) else 0)).sum

set_option maxHeartbeats 10000000 in
theorem aes_msb_decode_assignment (a : AesByte) :
    aesMsbDecode (aesMsbAssignment a) = a.val := by
  have h : ∀ a : AesByte, aesMsbDecode (aesMsbAssignment a) = a.val := by decide
  exact h a

theorem aes_msb_assignment_injective :
    Function.Injective aesMsbAssignment := by
  intro a b h
  apply Fin.ext
  have hd := congrArg aesMsbDecode h
  simpa only [aes_msb_decode_assignment] using hd


def aesMsbReverse (x : Assignment 8) : Assignment 8 :=
  fun i => x ⟨7-i.val,by have hi := i.isLt; omega⟩

theorem aes_msb_reverse_involution (x : Assignment 8) :
    aesMsbReverse (aesMsbReverse x) = x := by
  funext i
  unfold aesMsbReverse
  apply congrArg x
  apply Fin.ext
  change 7-(7-i.val) = i.val
  have hi := i.isLt
  omega

def aesMsbByte (x : Assignment 8) : AesByte :=
  binaryEncode 8 (aesMsbReverse x)

set_option maxHeartbeats 10000000 in
theorem aes_msb_byte_assignment (a : AesByte) :
    aesMsbByte (aesMsbAssignment a) = a := by
  have h : ∀ a : AesByte, aesMsbByte (aesMsbAssignment a) = a := by decide
  exact h a

theorem aes_msb_assignment_byte (x : Assignment 8) :
    aesMsbAssignment (aesMsbByte x) = x := by
  have he : binaryEncode 8 (aesMsbReverse (aesMsbAssignment (aesMsbByte x))) =
      binaryEncode 8 (aesMsbReverse x) := by
    change aesMsbByte (aesMsbAssignment (aesMsbByte x)) = _
    rw [aes_msb_byte_assignment]
    rfl
  have hr := (binaryEncode_bijective 8).1 _ _ he
  have hh := congrArg aesMsbReverse hr
  simpa only [aes_msb_reverse_involution] using hh

theorem aes_msb_assignment_bijective :
    Function.Injective aesMsbAssignment ∧
      (∀ x : Assignment 8, ∃ a : AesByte, aesMsbAssignment a = x) := by
  exact ⟨aes_msb_assignment_injective,fun x => ⟨aesMsbByte x,aes_msb_assignment_byte x⟩⟩


end CryptoQUBO
