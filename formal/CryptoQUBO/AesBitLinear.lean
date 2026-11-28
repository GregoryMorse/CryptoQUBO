module
public import CryptoQUBO.AesMsb
public import CryptoQUBO.XagSupport
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesLsbAssignment (a : AesByte) : Assignment 8 :=
  fun i => a.val.testBit i.val

theorem aes_byte_xor_test_bit (a b : AesByte) (i : Fin 8) :
    (aesByteXor a b).val.testBit i.val=
      Bool.xor (a.val.testBit i.val) (b.val.testBit i.val) := by
  change ((a.val ^^^ b.val)%2^8).testBit i.val=_
  rw [Nat.testBit_mod_two_pow,Nat.testBit_xor]
  simp only [i.isLt,decide_true,Bool.true_and]

theorem aes_msb_assignment_xor (a b : AesByte) (i : Fin 8) :
    aesMsbAssignment (aesByteXor a b) i=
      Bool.xor (aesMsbAssignment a i) (aesMsbAssignment b i) := by
  exact aes_byte_xor_test_bit a b ⟨7-i.val,by omega⟩

theorem aes_lsb_assignment_xor (a b : AesByte) (i : Fin 8) :
    aesLsbAssignment (aesByteXor a b) i=
      Bool.xor (aesLsbAssignment a i) (aesLsbAssignment b i) := by
  exact aes_byte_xor_test_bit a b i

def aesByteSupportXor {n : Nat} (rows : Fin n → AesByte) : List (Fin n) → AesByte
  | [] => 0
  | j::support => aesByteXor (rows j) (aesByteSupportXor rows support)

theorem aes_msb_support_xor {n : Nat} (rows : Fin n → AesByte)
    (support : List (Fin n)) (i : Fin 8) :
    aesMsbAssignment (aesByteSupportXor rows support) i=
      xagSupportParity support (fun j => aesMsbAssignment (rows j) i) := by
  induction support with
  | nil => simp [aesByteSupportXor,aesMsbAssignment,xagSupportParity]
  | cons j support ih =>
    rw [aesByteSupportXor,aes_msb_assignment_xor,ih,xagSupportParity]

theorem aes_lsb_support_xor {n : Nat} (rows : Fin n → AesByte)
    (support : List (Fin n)) (i : Fin 8) :
    aesLsbAssignment (aesByteSupportXor rows support) i=
      xagSupportParity support (fun j => aesLsbAssignment (rows j) i) := by
  induction support with
  | nil => simp [aesByteSupportXor,aesLsbAssignment,xagSupportParity]
  | cons j support ih =>
    rw [aesByteSupportXor,aes_lsb_assignment_xor,ih,xagSupportParity]

end CryptoQUBO
