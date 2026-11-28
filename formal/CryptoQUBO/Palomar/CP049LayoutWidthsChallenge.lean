module
public import Std

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def hashTotalWidth : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n+1, w => w 0 + hashTotalWidth n (fun i => w i.succ)

def hash32SixBlockWidths (t : Fin 6) : Nat := if t.val<5 then 6 else 2

def hash32OneBlockWidths (_ : Fin 32) : Nat := 1

theorem hash_32_six_block_total_width : hashTotalWidth 6 hash32SixBlockWidths=32 := by decide

theorem hash_32_one_block_total_width : hashTotalWidth 32 hash32OneBlockWidths=32 := by decide

end CryptoQUBO
