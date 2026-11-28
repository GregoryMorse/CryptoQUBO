module
public import CryptoQUBO.AesBasisMode7
@[expose] public section
namespace CryptoQUBO

def aesOutputBasisRows : List Nat := [3, 24, 25, 32, 64, 80, 144, 164]
def aesOutputBasisInverseRows : List Nat := [6, 7, 248, 50, 48, 8, 16, 112]

def aesRowParity (mask : Nat) (a : AesByte) : Bool :=
  (List.range 8).foldl (fun b i => Bool.xor b (mask.testBit i && a.val.testBit i)) false

def aesRowBasisApply (rows : List Nat) (a : AesByte) : AesByte :=
  aesByteFromNat ((List.ofFn fun (i : Fin 8) => if aesRowParity (rows.getD i.val 0) a then 2^i.val else 0).sum)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_output_basis_inverse (a : AesByte) :
    aesRowBasisApply aesOutputBasisInverseRows (aesRowBasisApply aesOutputBasisRows a) = a := by
  have h : ∀ a : AesByte, aesRowBasisApply aesOutputBasisInverseRows (aesRowBasisApply aesOutputBasisRows a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_output_basis_inverse_other (a : AesByte) :
    aesRowBasisApply aesOutputBasisRows (aesRowBasisApply aesOutputBasisInverseRows a) = a := by
  have h : ∀ a : AesByte, aesRowBasisApply aesOutputBasisRows (aesRowBasisApply aesOutputBasisInverseRows a) = a := by decide
  exact h a

theorem aes_output_basis_equivalence (x y : AesByte) :
    aesRowBasisApply aesOutputBasisRows x = aesRowBasisApply aesOutputBasisRows y ↔ x = y := by
  constructor
  · intro h
    have h' := congrArg (aesRowBasisApply aesOutputBasisInverseRows) h
    simpa only [aes_output_basis_inverse] using h'
  · intro h
    exact congrArg (aesRowBasisApply aesOutputBasisRows) h

theorem aes_output_basis_sbox_constraints (x z : AesByte) :
    aesRowBasisApply aesOutputBasisRows z = aesRowBasisApply aesOutputBasisRows (aesReferenceSbox x) ↔ z = aesReferenceSbox x :=
  aes_output_basis_equivalence _ _

end CryptoQUBO
