module
public import CryptoQUBO.TowerByte
@[expose] public section
namespace CryptoQUBO

def towerCodeScaleGF4 (a : GF4) : GF4 := ((Bool.xor a.2 a.1),a.1)

def towerCodeSquareGF4 (a : GF4) : GF4 := (a.2,a.1)

def towerCodeSquareScaleGF4 (a : GF4) : GF4 := (a.2,(Bool.xor a.2 a.1))

def towerCodeSquareScaleGF16 (a : GF16) : GF16 :=
  ((towerCodeSquareScaleGF4 ((towerCodeSquareGF4 (a.1)))),(towerCodeSquareGF4 ((gf4Add (a.2) (a.1)))))

def towerCodeInvGF256 (a : GF256) : GF256 :=
  let e := (gf16Mul (a.2) (a.1))
  let e := (gf16SourceInv ((gf16Add ((towerCodeSquareScaleGF16 ((gf16Add (a.2) (a.1))))) (e))))
  let c := (gf16Mul (e) (a.2))
  let d := (gf16Mul (e) (a.1))
  (c,d)

theorem tower_code_scale_gf4_correct (a : GF4) : towerCodeScaleGF4 a = gf4Scale a := rfl

theorem tower_code_square_gf4_correct (a : GF4) : towerCodeSquareGF4 a = gf4Square a := rfl

theorem tower_code_square_scale_gf4_correct (a : GF4) :
    towerCodeSquareScaleGF4 a = gf4SquareScaleArithmetic a := rfl

theorem tower_code_square_scale_gf16_correct (a : GF16) :
    towerCodeSquareScaleGF16 a = gf16SquareScaleArithmetic a := rfl

theorem tower_code_inverse_gf256_arithmetic (a : GF256) :
    towerCodeInvGF256 a = gf256InvArithmetic a := rfl

theorem tower_code_inverse_gf256_correct (a : GF256) :
    towerCodeInvGF256 a = gf256Inv a :=
  (tower_code_inverse_gf256_arithmetic a).trans (gf256_inverse_arithmetic_correct a)

end CryptoQUBO
