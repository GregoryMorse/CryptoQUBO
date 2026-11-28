module
public import CryptoQUBO.FieldCardinality
@[expose] public section
namespace CryptoQUBO
set_option maxRecDepth 12000
abbrev AesByte := Fin 256

def aesByteFromNat (n : Nat) : AesByte := ⟨n % 256,Nat.mod_lt n (by decide)⟩
def aesByteXor (a b : AesByte) : AesByte := aesByteFromNat (Nat.xor a.val b.val)

/-- GF(2) polynomial product, before modular reduction. Bit i is the x^i coefficient. -/
def aesCarrylessProduct (a b : AesByte) : Nat :=
  (List.range 8).foldl (fun acc i =>
    Nat.xor acc (if b.val.testBit i then a.val * 2^i else 0)) 0

/-- Polynomial long division for degree-at-most-14 byte products by x^8+x^4+x^3+x+1 (binary 0x11b). -/
def aesPolynomialReduce (p : Nat) : Nat :=
  (List.range 7).foldl (fun acc i =>
    let k := 14-i
    if acc.testBit k then Nat.xor acc (283 * 2^(k-8)) else acc) p

def aesPolynomialMul (a b : AesByte) : AesByte :=
  aesByteFromNat (aesPolynomialReduce (aesCarrylessProduct a b))

/-- Binary exponentiation; the exponent is consumed least-significant bit first. -/
def aesPowerBits : Nat → AesByte → Nat → AesByte → AesByte
  | 0,_,_,acc => acc
  | k+1,base,e,acc =>
    aesPowerBits k (aesPolynomialMul base base) (e / 2)
      (if e.testBit 0 then aesPolynomialMul acc base else acc)

def aesPolynomialPow (a : AesByte) (e : Nat) : AesByte := aesPowerBits (e.log2+1) a e 1
def aesPolynomialInv (a : AesByte) : AesByte :=
  if a.val = 0 then 0 else aesPolynomialPow a 254

def aesAffineBit (a : AesByte) (i : Nat) : Bool :=
  Bool.xor (a.val.testBit i)
    (Bool.xor (a.val.testBit ((i+4)%8))
      (Bool.xor (a.val.testBit ((i+5)%8))
        (Bool.xor (a.val.testBit ((i+6)%8)) (a.val.testBit ((i+7)%8)))))

def aesAffineLinear (a : AesByte) : AesByte :=
  aesByteFromNat ((List.ofFn fun (i : Fin 8) => if aesAffineBit a i.val then 2^i.val else 0).sum)
def aesAffine (a : AesByte) : AesByte := aesByteXor (aesAffineLinear a) 99

def aesInverseLinearBit (a : AesByte) (i : Nat) : Bool :=
  Bool.xor (a.val.testBit ((i+2)%8))
    (Bool.xor (a.val.testBit ((i+5)%8)) (a.val.testBit ((i+7)%8)))
def aesInverseLinear (a : AesByte) : AesByte :=
  aesByteFromNat ((List.ofFn fun (i : Fin 8) => if aesInverseLinearBit a i.val then 2^i.val else 0).sum)
def aesInverseAffine (a : AesByte) : AesByte := aesInverseLinear (aesByteXor a 99)

def aesReferenceSbox (a : AesByte) : AesByte := aesAffine (aesPolynomialInv a)
def aesReferenceInverseSbox (a : AesByte) : AesByte := aesPolynomialInv (aesInverseAffine a)

/-- Source column convention: input bit i selects columns[7-i]. -/
def aesBasisApply (columns : List Nat) (a : AesByte) : AesByte :=
  aesByteFromNat ((List.range 8).foldl (fun acc i =>
    Nat.xor acc (if a.val.testBit i then columns.getD (7-i) 0 else 0)) 0)

theorem aes_polynomial_product_example : aesPolynomialMul 87 19 = 254 := by decide
theorem aes_reference_zero : aesReferenceSbox 0 = 99 := by decide
theorem aes_reference_example : aesReferenceSbox 83 = 237 := by decide
theorem aes_polynomial_inverse_zero : aesPolynomialInv 0 = 0 := rfl

set_option maxHeartbeats 20000000 in
set_option maxRecDepth 6000 in
theorem aes_polynomial_inverse_law (a : AesByte) (ha : a ≠ 0) :
    aesPolynomialMul a (aesPolynomialInv a) = 1 := by
  have h : ∀ a : AesByte, a ≠ 0 → aesPolynomialMul a (aesPolynomialInv a) = 1 := by decide
  exact h a ha

set_option maxHeartbeats 20000000 in
set_option maxRecDepth 6000 in
theorem aes_polynomial_inverse_involution (a : AesByte) :
    aesPolynomialInv (aesPolynomialInv a) = a := by
  have h : ∀ a : AesByte, aesPolynomialInv (aesPolynomialInv a) = a := by decide
  exact h a

set_option maxRecDepth 6000 in
theorem aes_affine_inverse (a : AesByte) : aesInverseAffine (aesAffine a) = a := by
  have h : ∀ a : AesByte, aesInverseAffine (aesAffine a) = a := by decide
  exact h a

set_option maxRecDepth 6000 in
theorem aes_affine_inverse_other (a : AesByte) : aesAffine (aesInverseAffine a) = a := by
  have h : ∀ a : AesByte, aesAffine (aesInverseAffine a) = a := by decide
  exact h a

theorem aes_reference_sbox_inverse (a : AesByte) :
    aesReferenceInverseSbox (aesReferenceSbox a) = a := by
  unfold aesReferenceInverseSbox aesReferenceSbox
  rw [aes_affine_inverse, aes_polynomial_inverse_involution]

theorem aes_reference_sbox_inverse_other (a : AesByte) :
    aesReferenceSbox (aesReferenceInverseSbox a) = a := by
  unfold aesReferenceInverseSbox aesReferenceSbox
  rw [aes_polynomial_inverse_involution, aes_affine_inverse_other]

end CryptoQUBO
