module
public import CryptoQUBO.AesMixColumnsSourceBasis
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The concrete generator's False-filled input, with exactly input j set True. -/
def aesSourceBasisInput (j : Fin 32) : Assignment 32 := fun k => decide (k=j)

/-- One outer iteration of `_column_linear_source_masks`: every output entry
is ORed with the current input bit exactly when that basis output is True. -/
def aesSourceBasisMaskStep (transform : Assignment 32 → Assignment 32)
    (state : Fin 32 → Nat) (j : Fin 32) : Fin 32 → Nat := fun i =>
  if transform (aesSourceBasisInput j) i then state i ||| 2^j.val else state i

def aesSourceBasisMasks (transform : Assignment 32 → Assignment 32) : Fin 32 → Nat :=
  (List.finRange 32).foldl (aesSourceBasisMaskStep transform) (fun _ => 0)

theorem aes_source_basis_mask_step_bit (transform : Assignment 32 → Assignment 32)
    (state : Fin 32 → Nat) (j i : Fin 32) (k : Nat) :
    (aesSourceBasisMaskStep transform state j i).testBit k =
      ((state i).testBit k || (transform (aesSourceBasisInput j) i && decide (j.val=k))) := by
  cases h : transform (aesSourceBasisInput j) i <;>
    simp [aesSourceBasisMaskStep,h,Nat.testBit_or,Nat.testBit_two_pow,eq_comm]

/-- Repeated basis visits are retained: the source accumulator uses OR, not XOR. -/
theorem aes_source_basis_mask_loop_bit (transform : Assignment 32 → Assignment 32)
    (steps : List (Fin 32)) (state : Fin 32 → Nat) (i : Fin 32) (k : Nat) :
    ((steps.foldl (aesSourceBasisMaskStep transform) state) i).testBit k =
      ((state i).testBit k || steps.any
        (fun j => transform (aesSourceBasisInput j) i && decide (j.val=k))) := by
  induction steps generalizing state with
  | nil => simp
  | cons j rest ih =>
    simp only [List.foldl_cons,ih,aes_source_basis_mask_step_bit,List.any_cons]
    exact Bool.or_assoc _ _ _

/-- Exact result of all 32 standard-basis visits, for an arbitrary transform.
No assumption of linearity or inference about non-basis inputs is made here. -/
theorem aes_source_basis_masks_bit (transform : Assignment 32 → Assignment 32)
    (i j : Fin 32) :
    (aesSourceBasisMasks transform i).testBit j.val =
      transform (aesSourceBasisInput j) i := by
  rw [aesSourceBasisMasks,aes_source_basis_mask_loop_bit]
  simp only [Nat.zero_testBit,Bool.false_or]
  apply Bool.eq_iff_iff.mpr
  simp only [List.any_eq_true,List.mem_finRange,Bool.and_eq_true,decide_eq_true_eq,true_and]
  constructor
  · rintro ⟨x,h,hx⟩
    have same : x=j := Fin.ext hx
    subst x
    exact h
  · intro h
    exact ⟨j,h,rfl⟩

theorem aes_source_basis_masks_support (transform : Assignment 32 → Assignment 32)
    (i : Fin 32) :
    currentAffineMaskSupport 32 (aesSourceBasisMasks transform i) =
      (List.finRange 32).filter (fun j => transform (aesSourceBasisInput j) i) := by
  unfold currentAffineMaskSupport
  congr 1
  funext j
  exact aes_source_basis_masks_bit transform i j

end CryptoQUBO
