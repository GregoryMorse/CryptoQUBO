module
public import CryptoQUBO.AesBitLinear
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

abbrev AesColumn := Fin 4 → AesByte

def aesColumnIndex (row : Fin 4) (b : Fin 8) : Fin 32 :=
  ⟨row.val*8+b.val,by have hr := row.isLt; have hb := b.isLt; omega⟩

def aesColumnRow (i : Fin 32) : Fin 4 := ⟨i.val/8,by have hi := i.isLt; omega⟩

def aesColumnBit (i : Fin 32) : Fin 8 := ⟨i.val%8,Nat.mod_lt _ (by decide)⟩

def aesColumnLsbAssignment (column : AesColumn) : Assignment 32 :=
  fun i => aesLsbAssignment (column (aesColumnRow i)) (aesColumnBit i)

theorem aes_lsb_assignment_injective : Function.Injective aesLsbAssignment := by
  intro a b h
  apply aes_msb_assignment_injective
  funext i
  exact congrFun h ⟨7-i.val,by omega⟩

theorem aes_column_lsb_at (column : AesColumn) (row : Fin 4) (b : Fin 8) :
    aesColumnLsbAssignment column (aesColumnIndex row b)=
      aesLsbAssignment (column row) b := by
  have hr : aesColumnRow (aesColumnIndex row b)=row := by
    apply Fin.ext
    simp only [aesColumnRow,aesColumnIndex,Fin.val_mk]
    have hb := b.isLt
    omega
  have hb : aesColumnBit (aesColumnIndex row b)=b := by
    apply Fin.ext
    simp only [aesColumnBit,aesColumnIndex,Fin.val_mk]
    have hb := b.isLt
    omega
  simp only [aesColumnLsbAssignment,hr,hb]

theorem aes_column_lsb_injective : Function.Injective aesColumnLsbAssignment := by
  intro a b h
  funext row
  apply aes_lsb_assignment_injective
  funext bitIndex
  have hb := congrFun h (aesColumnIndex row bitIndex)
  simpa only [aes_column_lsb_at] using hb

end CryptoQUBO
