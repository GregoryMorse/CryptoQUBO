module
public import CryptoQUBO.AesRotRconByteCoefficientLayout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def gf4OutputCoefficientFlags (c0 c1 : Bool) : Assignment 6 :=
  fun i => if i.val=4 then c0 else if i.val=5 then c1 else false

def gf16OutputCoefficientFlags (c0 c1 c2 c3 : Bool) : Assignment 8 :=
  fun i => if i.val=4 then c0 else if i.val=5 then c1
    else if i.val=6 then c2 else if i.val=7 then c3 else false

/-- The two papers print the same GF4 polynomial,with two private variables. -/
theorem small_gf4_published_current_coefficient_identity :
    publishedGF4Qubo=currentGF4Qubo := rfl

theorem small_gf4_original_coefficient_bounds_attained :
    (∀ i : Fin 8, (currentGF4Qubo.linear i).natAbs≤17) ∧
    (∀ i j : Fin 8, (currentGF4Qubo.pair i j).natAbs≤18) ∧
    currentGF4Qubo.linear 5=17 ∧ currentGF4Qubo.pair 5 7 = -18 := by
  decide +kernel

theorem small_current_gf16_original_coefficient_bounds_attained :
    (∀ i : Fin 9, (currentGF16Qubo.linear i).natAbs≤36) ∧
    (∀ i j : Fin 9, (currentGF16Qubo.pair i j).natAbs≤38) ∧
    currentGF16Qubo.linear 2=36 ∧ currentGF16Qubo.pair 0 4=38 := by
  decide +kernel

theorem small_published_gf16_original_coefficient_bounds_attained :
    (∀ i : Fin 9, (publishedGF16Qubo.linear i).natAbs≤73) ∧
    (∀ i j : Fin 9, (publishedGF16Qubo.pair i j).natAbs≤75) ∧
    publishedGF16Qubo.linear 3=73 ∧ publishedGF16Qubo.pair 7 8=75 := by
  decide +kernel

/-- All four output masks of the small GF4 polynomial have diagonal magnitude≤21. -/
theorem small_gf4_output_flip_diagonal_bound (c0 c1 : Bool) :
    ∀ i : Fin 8,
      ((flipInputQubo 6 2 (gf4OutputCoefficientFlags c0 c1) currentGF4Qubo).linear i).natAbs≤21 := by
  cases c0 <;> cases c1 <;> decide +kernel

theorem small_gf4_output_flip_diagonal_attained :
    (flipInputQubo 6 2 (gf4OutputCoefficientFlags true false) currentGF4Qubo).linear 7=21 := by
  decide +kernel

/-- The corrected GF16 polynomial's output-flip maximum is an auxiliary diagonal113. -/
theorem small_current_gf16_output_flip_diagonal_bound (c0 c1 c2 c3 : Bool) :
    ∀ i : Fin 9,
      ((flipInputQubo 8 1 (gf16OutputCoefficientFlags c0 c1 c2 c3) currentGF16Qubo).linear i).natAbs≤113 := by
  cases c0 <;> cases c1 <;> cases c2 <;> cases c3 <;> decide +kernel

theorem small_current_gf16_output_flip_diagonal_attained :
    (flipInputQubo 8 1 (gf16OutputCoefficientFlags true true true true) currentGF16Qubo).linear 8=113 := by
  decide +kernel

theorem small_published_gf16_output_flip_diagonal_bound (c0 c1 c2 c3 : Bool) :
    ∀ i : Fin 9,
      ((flipInputQubo 8 1 (gf16OutputCoefficientFlags c0 c1 c2 c3) publishedGF16Qubo).linear i).natAbs≤175 := by
  cases c0 <;> cases c1 <;> cases c2 <;> cases c3 <;> decide +kernel

theorem small_published_gf16_output_flip_diagonal_attained :
    (flipInputQubo 8 1 (gf16OutputCoefficientFlags true true true true) publishedGF16Qubo).linear 8=175 := by
  decide +kernel

/-- Pair bounds are reused structurally under every output mask,without enumerating them. -/
theorem small_gf4_output_flip_pair_bound (c0 c1 : Bool) (i j : Fin 8) (hij : i.val<j.val) :
    ((flipInputQubo 6 2 (gf4OutputCoefficientFlags c0 c1) currentGF4Qubo).pair i j).natAbs≤18 := by
  rw [flip_input_pair_magnitude _ _ _ _ _ _ hij]
  exact small_gf4_original_coefficient_bounds_attained.2.1 i j

theorem small_current_gf16_output_flip_pair_bound (c0 c1 c2 c3 : Bool)
    (i j : Fin 9) (hij : i.val<j.val) :
    ((flipInputQubo 8 1 (gf16OutputCoefficientFlags c0 c1 c2 c3) currentGF16Qubo).pair i j).natAbs≤38 := by
  rw [flip_input_pair_magnitude _ _ _ _ _ _ hij]
  exact small_current_gf16_original_coefficient_bounds_attained.2.1 i j

theorem small_published_gf16_output_flip_pair_bound (c0 c1 c2 c3 : Bool)
    (i j : Fin 9) (hij : i.val<j.val) :
    ((flipInputQubo 8 1 (gf16OutputCoefficientFlags c0 c1 c2 c3) publishedGF16Qubo).pair i j).natAbs≤75 := by
  rw [flip_input_pair_magnitude _ _ _ _ _ _ hij]
  exact small_published_gf16_original_coefficient_bounds_attained.2.1 i j

end CryptoQUBO
