module
public import CryptoQUBO.AesMixColumnRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

-- Byte indices are little endian. The generic program records the ordered
-- source's saved t/u and its four writes; support lists retain repeated wires.
def aesSourceByteXor {α : Type} (add : α → α → α)
    (a b : Fin 8 → α) : Fin 8 → α := fun i => add (a i) (b i)

def aesSourceXtime {α : Type} (zero : α) (add : α → α → α)
    (a : Fin 8 → α) : Fin 8 → α := fun i =>
  add (if h : i.val = 0 then zero else a ⟨i.val - 1, by omega⟩)
    (if i.val = 0 ∨ i.val = 1 ∨ i.val = 3 ∨ i.val = 4 then a 7 else zero)

-- The source's integer_to_bits(0x1B, 8), AND with a[-1], and
-- [false] + a[:-1] are interpreted literally before identifying the taps.
def aesPythonXtimeBits (a : Fin 8 → Bool) : Fin 8 → Bool := fun i =>
  Bool.xor (if h : i.val = 0 then false else a ⟨i.val - 1, by omega⟩)
    (Bool.and (decide ((27 / 2 ^ i.val) % 2 = 1)) (a 7))

theorem aes_source_xtime_literal_taps : ∀ i : Fin 8,
    decide ((27 / 2 ^ i.val) % 2 = 1) =
      decide (i.val = 0 ∨ i.val = 1 ∨ i.val = 3 ∨ i.val = 4) := by
  decide +kernel

theorem aes_python_xtime_bits (a : Fin 8 → Bool) :
    aesPythonXtimeBits a = aesSourceXtime false Bool.xor a := by
  funext i
  by_cases ht : i.val = 0 ∨ i.val = 1 ∨ i.val = 3 ∨ i.val = 4 <;>
    simp [aesPythonXtimeBits, aesSourceXtime, aes_source_xtime_literal_taps]

def aesSourceColumn {α : Type} (a0 a1 a2 a3 : α) : Fin 4 → α :=
  fun r => if r.val = 0 then a0 else if r.val = 1 then a1 else
    if r.val = 2 then a2 else a3

def aesSourceForward {α : Type} (zero : α) (add : α → α → α)
    (a : Fin 4 → Fin 8 → α) : Fin 4 → Fin 8 → α :=
  let xor := aesSourceByteXor add
  let xtime := aesSourceXtime zero add
  let t := xor (xor (a 0) (a 1)) (xor (a 2) (a 3))
  let u := a 0
  let a0 := xor (xor (a 0) t) (xtime (xor (a 0) (a 1)))
  let a1 := xor (xor (a 1) t) (xtime (xor (a 1) (a 2)))
  let a2 := xor (xor (a 2) t) (xtime (xor (a 2) (a 3)))
  let a3 := xor (xor (a 3) t) (xtime (xor (a 3) u))
  (aesSourceColumn a0 a1 a2 a3)

def aesSourceInverseExpanded {α : Type} (zero : α) (add : α → α → α)
    (a : Fin 4 → Fin 8 → α) : Fin 4 → Fin 8 → α :=
  let xor := aesSourceByteXor add
  let xtime := aesSourceXtime zero add
  let u := xtime (xtime (xor (a 0) (a 2)))
  let v := xtime (xtime (xor (a 1) (a 3)))
  let a0 := xor (a 0) u
  let a1 := xor (a 1) v
  let a2 := xor (a 2) u
  let a3 := xor (a 3) v
  aesSourceForward zero add (aesSourceColumn a0 a1 a2 a3)

def aesSourceInputSupports : Fin 4 → Fin 8 → List (Fin 32) :=
  fun r b => [⟨8 * r.val + b.val, by omega⟩]

def aesSourceUnflatten {α : Type} (z : Fin 32 → α) : Fin 4 → Fin 8 → α :=
  fun r b => z ⟨8 * r.val + b.val, by omega⟩

def aesSourceFlatten {α : Type} (a : Fin 4 → Fin 8 → α) : Fin 32 → α :=
  fun i => a ⟨i.val / 8, by omega⟩ ⟨i.val % 8, by omega⟩

def aesSourceForwardProgramRows : Fin 32 → List (Fin 32) :=
  aesSourceFlatten (aesSourceForward [] List.append aesSourceInputSupports)

def aesSourceInverseProgramRows : Fin 32 → List (Fin 32) :=
  aesSourceFlatten (aesSourceInverseExpanded [] List.append aesSourceInputSupports)

theorem aes_source_xtime_support_sound (a : Fin 8 → List (Fin 32))
    (z : Assignment 32) :
    (fun i => xagSupportParity (aesSourceXtime [] List.append a i) z) =
      aesSourceXtime false Bool.xor (fun i => xagSupportParity (a i) z) := by
  funext i
  simp only [aesSourceXtime]
  split <;> split <;> simp_all [xag_support_append]

theorem aes_source_xor_support_sound (a b : Fin 8 → List (Fin 32))
    (z : Assignment 32) :
    (fun i => xagSupportParity (aesSourceByteXor List.append a b i) z) =
      aesSourceByteXor Bool.xor (fun i => xagSupportParity (a i) z)
        (fun i => xagSupportParity (b i) z) := by
  funext i
  exact xag_support_append (a i) (b i) z

theorem aes_source_xtime_support_at (a : Fin 8 → List (Fin 32))
    (z : Assignment 32) (i : Fin 8) :
    xagSupportParity (aesSourceXtime [] List.append a i) z =
      aesSourceXtime false Bool.xor (fun j => xagSupportParity (a j) z) i :=
  congrFun (aes_source_xtime_support_sound a z) i

theorem aes_source_forward_support_sound (a : Fin 4 → Fin 8 → List (Fin 32))
    (z : Assignment 32) :
    (fun r i => xagSupportParity (aesSourceForward [] List.append a r i) z) =
      aesSourceForward false Bool.xor (fun r i => xagSupportParity (a r i) z) := by
  funext r i
  have hr : r = ⟨0, by decide⟩ ∨ r = ⟨1, by decide⟩ ∨ r = ⟨2, by decide⟩ ∨ r = ⟨3, by decide⟩ := by
    simp only [Fin.ext_iff]
    change r.val = 0 ∨ r.val = 1 ∨ r.val = 2 ∨ r.val = 3
    omega
  rcases hr with hr | hr | hr | hr <;> subst r <;>
    dsimp only [aesSourceForward, aesSourceColumn] <;>
    simp [aesSourceByteXor,
      xag_support_append, aes_source_xtime_support_at] <;> rfl

theorem aes_source_inverse_support_sound (a : Fin 4 → Fin 8 → List (Fin 32))
    (z : Assignment 32) :
    (fun r i => xagSupportParity (aesSourceInverseExpanded [] List.append a r i) z) =
      aesSourceInverseExpanded false Bool.xor (fun r i => xagSupportParity (a r i) z) := by
  simp only [aesSourceInverseExpanded, aes_source_forward_support_sound]
  congr 1
  funext r i
  have hr : r = ⟨0, by decide⟩ ∨ r = ⟨1, by decide⟩ ∨ r = ⟨2, by decide⟩ ∨ r = ⟨3, by decide⟩ := by
    simp only [Fin.ext_iff]
    change r.val = 0 ∨ r.val = 1 ∨ r.val = 2 ∨ r.val = 3
    omega
  rcases hr with hr | hr | hr | hr <;> subst r <;>
    dsimp only [aesSourceColumn] <;>
    simp [aesSourceByteXor, xag_support_append,
      aes_source_xtime_support_at] <;> rfl

set_option maxRecDepth 50000 in
set_option maxHeartbeats 200000000 in
theorem aes_source_forward_program_coefficients : ∀ i j : Fin 32,
    xagAffineLinear (xagSupportAffine (aesSourceForwardProgramRows i)) j % 2 =
      xagAffineLinear (xagSupportAffine (aesMixForwardSourceRows i)) j % 2 := by
  decide +kernel

set_option maxRecDepth 50000 in
set_option maxHeartbeats 200000000 in
theorem aes_source_inverse_program_coefficients : ∀ i j : Fin 32,
    xagAffineLinear (xagSupportAffine (aesSourceInverseProgramRows i)) j % 2 =
      xagAffineLinear (xagSupportAffine (aesMixInverseSourceRows i)) j % 2 := by
  decide +kernel

theorem aes_source_forward_program_all_inputs (z : Assignment 32) :
    aesSourceFlatten (aesSourceForward false Bool.xor (aesSourceUnflatten z)) =
      xagApplyLinearRows aesMixForwardSourceRows z := by
  have hs := aes_source_forward_support_sound aesSourceInputSupports z
  simp only [aesSourceInputSupports, xagSupportParity, Bool.xor_false] at hs
  change (fun i : Fin 32 => aesSourceForward false Bool.xor (aesSourceUnflatten z)
    ⟨i.val / 8, by omega⟩ ⟨i.val % 8, by omega⟩) = _
  funext i
  calc
    _ = xagSupportParity (aesSourceForwardProgramRows i) z :=
      (congrFun (congrFun hs ⟨i.val / 8, by omega⟩) ⟨i.val % 8, by omega⟩).symm
    _ = _ := xag_support_mod_two_congr _ _ (aes_source_forward_program_coefficients i) z

theorem aes_source_inverse_program_all_inputs (z : Assignment 32) :
    aesSourceFlatten (aesSourceInverseExpanded false Bool.xor (aesSourceUnflatten z)) =
      xagApplyLinearRows aesMixInverseSourceRows z := by
  have hs := aes_source_inverse_support_sound aesSourceInputSupports z
  simp only [aesSourceInputSupports, xagSupportParity, Bool.xor_false] at hs
  change (fun i : Fin 32 => aesSourceInverseExpanded false Bool.xor (aesSourceUnflatten z)
    ⟨i.val / 8, by omega⟩ ⟨i.val % 8, by omega⟩) = _
  funext i
  calc
    _ = xagSupportParity (aesSourceInverseProgramRows i) z :=
      (congrFun (congrFun hs ⟨i.val / 8, by omega⟩) ⟨i.val % 8, by omega⟩).symm
    _ = _ := xag_support_mod_two_congr _ _ (aes_source_inverse_program_coefficients i) z

end CryptoQUBO
