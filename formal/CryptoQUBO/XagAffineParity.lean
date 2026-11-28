module
public import CryptoQUBO.XagAffineCoefficients
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagIntegerParity (value : Int) : Bool := decide (value%2=1)

theorem xag_integer_parity_add (a b : Int) :
    xagIntegerParity (a+b)=Bool.xor (xagIntegerParity a) (xagIntegerParity b) := by
  unfold xagIntegerParity
  by_cases ha : a%2=1 <;> by_cases hb : b%2=1 <;> by_cases hc : (a+b)%2=1 <;>
    simp [ha,hb,hc]
  all_goals omega

theorem xag_integer_parity_bit (b : Bool) : xagIntegerParity (bit b)=b := by
  cases b <;> rfl

theorem xag_sum_fn_mod_two_congr (n : Nat) (a b : Fin n → Int)
    (h : ∀ i, a i%2=b i%2) : sumFn n a%2=sumFn n b%2 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    change (a 0+sumFn n (fun i => a i.succ))%2=
      (b 0+sumFn n (fun i => b i.succ))%2
    calc
      (a 0+sumFn n (fun i => a i.succ))%2 =
          (a 0%2+(sumFn n (fun i => a i.succ))%2)%2 := Int.add_emod _ _ _
      _ = (b 0%2+(sumFn n (fun i => b i.succ))%2)%2 := by
        rw [h 0,ih (fun i => a i.succ) (fun i => b i.succ) (fun i => h i.succ)]
      _ = (b 0+sumFn n (fun i => b i.succ))%2 := (Int.add_emod _ _ _).symm

def xagAffineParity {n : Nat} (a : Affine n) (z : Assignment n) : Bool :=
  xagIntegerParity (affineEval a z)

theorem xag_affine_parity_append {n : Nat} (a b : Affine n) (z : Assignment n) :
    xagAffineParity (a++b) z=Bool.xor (xagAffineParity a z) (xagAffineParity b z) := by
  rw [xagAffineParity,affineEval_append,xag_integer_parity_add]
  rfl

theorem xag_affine_parity_coefficients {n : Nat} (a b : Affine n)
    (hc : xagAffineConstant a%2=xagAffineConstant b%2)
    (hl : ∀ i, xagAffineLinear a i%2=xagAffineLinear b i%2) (z : Assignment n) :
    xagAffineParity a z=xagAffineParity b z := by
  have hp (i : Fin n) :
      (xagAffineLinear a i*bit (z i))%2=(xagAffineLinear b i*bit (z i))%2 := by
    cases hz : z i with
    | false => simp [bit]
    | true => simpa only [hz,bit,↓reduceIte,Int.mul_one] using hl i
  have he : affineEval a z%2=affineEval b z%2 := by
    rw [xag_affine_coefficients_eval,xag_affine_coefficients_eval]
    calc
      (xagAffineConstant a+sumFn n (fun i => xagAffineLinear a i*bit (z i)))%2 =
          (xagAffineConstant a%2+(sumFn n (fun i => xagAffineLinear a i*bit (z i)))%2)%2 := Int.add_emod _ _ _
      _ = (xagAffineConstant b%2+(sumFn n (fun i => xagAffineLinear b i*bit (z i)))%2)%2 := by
        rw [hc,xag_sum_fn_mod_two_congr n _ _ hp]
      _ = (xagAffineConstant b+sumFn n (fun i => xagAffineLinear b i*bit (z i)))%2 :=
        (Int.add_emod _ _ _).symm
  simp only [xagAffineParity,xagIntegerParity,he]

def xagAffineSupportRows {n m : Nat} (rows : Fin m → Affine n) :
    List (Fin m) → Affine n
  | [] => []
  | i::support => rows i++xagAffineSupportRows rows support

theorem xag_affine_support_rows_parity {n m : Nat} (rows : Fin m → Affine n)
    (support : List (Fin m)) (z : Assignment n) :
    xagAffineParity (xagAffineSupportRows rows support) z=
      xagSupportParity support (fun i => xagAffineParity (rows i) z) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    rw [xagAffineSupportRows,xag_affine_parity_append,ih,xagSupportParity]

theorem xag_affine_zero_parity {n : Nat} (a : Affine n) (z : Assignment n)
    (h : affineEval a z=0) : xagAffineParity a z=false := by
  rw [xagAffineParity,h]
  rfl

end CryptoQUBO
