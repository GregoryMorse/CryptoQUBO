module
public import CryptoQUBO.CurrentWffPrivateRoot
public import Mathlib.Logic.Equiv.List
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Concrete finite integer tuples for the logical-marker interface. A tuple's
-- ordered entries are represented by List Int; the Nat in a raw payload field
-- is a lossless encoding of those entries, not the singleton salt itself.
-- This codec does not cover arbitrary Python objects/custom equality.
def currentWffPythonTupleLabel (entries : List Int) : Nat := Encodable.encode entries

def currentWffPythonTuplePayload (label : Nat) : List Int :=
  (Encodable.decode (α := List Int) label).getD []

def currentWffPythonSaltTuple (salt : Nat) : List Int := [Int.ofNat salt]

theorem current_wff_python_tuple_payload_roundtrip (entries : List Int) :
    currentWffPythonTuplePayload (currentWffPythonTupleLabel entries) = entries := by
  simp [currentWffPythonTuplePayload,currentWffPythonTupleLabel]

theorem current_wff_python_salt_tuple_injective :
    Function.Injective currentWffPythonSaltTuple := by
  intro a b equal
  exact Int.ofNat.inj (List.cons.inj equal).1

-- The actual wrapper label is constructed from the computed first-miss tuple;
-- it no longer requires a supplied payload-label/search equality.
def currentWffPythonPrivateTupleLabel (used : Finset (List Int)) : Nat :=
  currentWffPythonTupleLabel (currentWffPythonSaltTuple
    (currentWffPayloadSearch currentWffPythonSaltTuple
      current_wff_python_salt_tuple_injective used 0))

theorem current_wff_python_private_tuple_codec (used : Finset (List Int)) :
    currentWffPythonTuplePayload (currentWffPythonPrivateTupleLabel used) =
      currentWffPythonSaltTuple (currentWffPayloadSearch currentWffPythonSaltTuple
        current_wff_python_salt_tuple_injective used 0) := by
  exact current_wff_python_tuple_payload_roundtrip _

end CryptoQUBO
