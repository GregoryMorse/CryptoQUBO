module
public import CryptoQUBO.AesMixColumnsAffineCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Finite hashable scalar/list/tuple values. A list's identity is separate
from its contents. Cyclic heaps and additional Python scalar classes require
their own source codec; this type does not silently identify them. -/
inductive AesAffinePythonValue where
  | boolean : Bool → AesAffinePythonValue
  | integer : Int → AesAffinePythonValue
  | text : String → AesAffinePythonValue
  | none : AesAffinePythonValue
  | tuple : List AesAffinePythonValue → AesAffinePythonValue
  | list : Nat → List AesAffinePythonValue → AesAffinePythonValue

/-- Python hash-key equality identifies Bool with its integer0/1 value.
Lists and tuples freeze to the same recursive tuple key. -/
inductive AesAffineFrozenKey where
  | integer : Int → AesAffineFrozenKey
  | text : String → AesAffineFrozenKey
  | none : AesAffineFrozenKey
  | tuple : List AesAffineFrozenKey → AesAffineFrozenKey

def aesAffinePythonQuboShape : List AesAffinePythonValue → Bool
  | [.integer tag, _, _, _] => decide (tag = 18)
  | _ => false

/-- Exact local freeze recursion. QUBO marker payloads are never traversed. -/
def aesAffinePythonFreeze (value : AesAffinePythonValue) : AesAffineFrozenKey :=
  match value with
  | .boolean b => .integer (if b then 1 else 0)
  | .integer n => .integer n
  | .text name => .text name
  | .none => .none
  | .tuple children => .tuple (children.attach.map (fun child => aesAffinePythonFreeze child.val))
  | .list identity children =>
    if aesAffinePythonQuboShape children then
      .tuple [.integer 18, .integer (Int.ofNat identity)]
    else .tuple (children.attach.map (fun child => aesAffinePythonFreeze child.val))
termination_by sizeOf value
decreasing_by all_goals simp_wf; have h := List.sizeOf_lt_of_mem child.property; omega

theorem aes_affine_freeze_scalar (n : Int) (name : String) :
    aesAffinePythonFreeze (.boolean false) = .integer 0 ∧
    aesAffinePythonFreeze (.boolean true) = .integer 1 ∧
    aesAffinePythonFreeze (.integer n) = .integer n ∧
    aesAffinePythonFreeze (.text name) = .text name ∧
    aesAffinePythonFreeze .none = .none := by
  simp only [aesAffinePythonFreeze, Bool.false_eq_true, ite_false, ite_true, and_self]

theorem aes_affine_freeze_tuple (children : List AesAffinePythonValue) :
    aesAffinePythonFreeze (.tuple children) =
      .tuple (children.map aesAffinePythonFreeze) := by
  rw [aesAffinePythonFreeze]
  congr 1
  simp

theorem aes_affine_freeze_list (identity : Nat) (children : List AesAffinePythonValue)
    (ordinary : aesAffinePythonQuboShape children = false) :
    aesAffinePythonFreeze (.list identity children) =
      .tuple (children.map aesAffinePythonFreeze) := by
  rw [aesAffinePythonFreeze, ordinary]
  simp

theorem aes_affine_freeze_qubo (identity : Nat) (index specification inputs : AesAffinePythonValue) :
    aesAffinePythonFreeze (.list identity [.integer 18, index, specification, inputs]) =
      .tuple [.integer 18, .integer (Int.ofNat identity)] := by
  rw [aesAffinePythonFreeze]
  rfl

theorem aes_affine_freeze_qubo_payload_irrelevant (identity : Nat)
    (index specification inputs otherIndex otherSpec otherInputs : AesAffinePythonValue) :
    aesAffinePythonFreeze (.list identity [.integer 18, index, specification, inputs]) =
      aesAffinePythonFreeze (.list identity [.integer 18, otherIndex, otherSpec, otherInputs]) := by
  rw [aes_affine_freeze_qubo, aes_affine_freeze_qubo]

theorem aes_affine_freeze_qubo_identity (first second : Nat)
    (index specification inputs otherIndex otherSpec otherInputs : AesAffinePythonValue) :
    aesAffinePythonFreeze (.list first [.integer 18, index, specification, inputs]) =
      aesAffinePythonFreeze (.list second [.integer 18, otherIndex, otherSpec, otherInputs]) ↔
      first = second := by
  rw [aes_affine_freeze_qubo, aes_affine_freeze_qubo]
  simp

theorem aes_affine_freeze_ordinary_list_tuple (identity : Nat)
    (children : List AesAffinePythonValue) (ordinary : aesAffinePythonQuboShape children = false) :
    aesAffinePythonFreeze (.list identity children) = aesAffinePythonFreeze (.tuple children) := by
  rw [aes_affine_freeze_list identity children ordinary, aes_affine_freeze_tuple]

theorem aes_affine_freeze_ordinary_identity_irrelevant (first second : Nat)
    (children : List AesAffinePythonValue) (ordinary : aesAffinePythonQuboShape children = false) :
    aesAffinePythonFreeze (.list first children) = aesAffinePythonFreeze (.list second children) := by
  rw [aes_affine_freeze_list first children ordinary, aes_affine_freeze_list second children ordinary]

/-- This possible key collision is retained. A source-value meaning bridge
must justify the supported WFF domain; raw freeze is not globally injective. -/
theorem aes_affine_freeze_qubo_tuple_collision (identity : Nat)
    (index specification inputs : AesAffinePythonValue) :
    aesAffinePythonFreeze (.list identity [.integer 18, index, specification, inputs]) =
      aesAffinePythonFreeze (.tuple [.integer 18, .integer (Int.ofNat identity)]) := by
  rw [aes_affine_freeze_qubo, aes_affine_freeze_tuple]
  simp only [List.map_cons, List.map_nil, aesAffinePythonFreeze]

end CryptoQUBO
