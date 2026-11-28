module
public import CryptoQUBO.Basic
@[expose] public section

namespace CryptoQUBO

def natBit (b : Bool) : Nat := if b then 1 else 0

/-- Little-endian ordinary binary weights, evaluated on exactly `width` Booleans. -/
def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega

theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega

theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) :
    ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv
      omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    by_cases hr : value % 2 = 0
    · refine ⟨Fin.cases false tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega
    · refine ⟨Fin.cases true tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega

theorem binaryValue_injective (width : Nat) (x y : Assignment width)
    (h : binaryValue width x = binaryValue width y) : x = y := by
  induction width with
  | zero => funext i; exact Fin.elim0 i
  | succ width ih =>
    have h0 : x 0 = y 0 := by
      cases hx : x 0 <;> cases hy : y 0 <;>
        simp [binaryValue, natBit, hx, hy] at h ⊢ <;> omega
    have ht : binaryValue width (fun i => x i.succ) =
        binaryValue width (fun i => y i.succ) := by
      simp only [binaryValue] at h
      rw [h0] at h
      omega
    have hs := ih (fun i => x i.succ) (fun i => y i.succ) ht
    funext i
    exact Fin.cases h0 (fun j => congrFun hs j) i

/-- This explicit bijection witnesses exactly `2^width` Boolean assignments. -/
def binaryEncode (width : Nat) (x : Assignment width) : Fin (2 ^ width) :=
  ⟨binaryValue width x, binaryValue_bound width x⟩

theorem binaryEncode_bijective (width : Nat) :
    (∀ x y, binaryEncode width x = binaryEncode width y → x = y) ∧
    (∀ value : Fin (2 ^ width), ∃ x, binaryEncode width x = value) := by
  constructor
  · intro x y h
    exact binaryValue_injective width x y (congrArg Fin.val h)
  · intro value
    obtain ⟨x, hx⟩ := binaryValue_covers width value.val value.isLt
    exact ⟨x, Fin.ext hx⟩

/-- Eq. (15), minus its constant one. The distinguished highest bit is separated
    from the `lowerWidth` ordinary low bits, so no negative-width index occurs. -/
def relaxedValue (lowerWidth cap : Nat) (x : Bool × Assignment lowerWidth) : Nat :=
  binaryValue lowerWidth x.2 + (cap + 1 - 2 ^ lowerWidth) * natBit x.1

theorem relaxedValue_bound (width cap : Nat)
    (hlo : 2 ^ width ≤ cap + 1) (x : Bool × Assignment width) :
    relaxedValue width cap x ≤ cap := by
  have hb := binaryValue_bound width x.2
  cases hx : x.1 <;> simp [relaxedValue, natBit, hx] <;> omega

theorem relaxedValue_covers (width cap value : Nat)
    (hlo : 2 ^ width ≤ cap + 1) (hhi : cap + 1 ≤ 2 ^ (width + 1))
    (hv : value ≤ cap) :
    ∃ x : Bool × Assignment width, relaxedValue width cap x = value := by
  by_cases hb : value < 2 ^ width
  · obtain ⟨tail, ht⟩ := binaryValue_covers width value hb
    exact ⟨(false, tail), by simp [relaxedValue, natBit, ht]⟩
  · have hc : cap + 1 - 2 ^ width ≤ value := by
      simp only [Nat.pow_succ] at hhi
      omega
    have ht : value - (cap + 1 - 2 ^ width) < 2 ^ width := by omega
    obtain ⟨tail, ht⟩ := binaryValue_covers width _ ht
    refine ⟨(true, tail), ?_⟩
    simp [relaxedValue, natBit, ht]
    omega

theorem relaxedValue_exact_range (width cap value : Nat)
    (hlo : 2 ^ width ≤ cap + 1) (hhi : cap + 1 ≤ 2 ^ (width + 1)) :
    (∃ x : Bool × Assignment width, relaxedValue width cap x = value) ↔ value ≤ cap := by
  constructor
  · rintro ⟨x, hx⟩
    rw [← hx]
    exact relaxedValue_bound width cap hlo x
  · exact relaxedValue_covers width cap value hlo hhi

/-- Floor-log brackets are derived from the core recursive definition, including
    the lower boundary; no real logarithm or external certificate is assumed. -/
theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) := by
  by_cases htwo : 2 ≤ value
  · have hq : 0 < value / 2 := by omega
    obtain ⟨hl, hu⟩ := log2_power_bracket (value / 2) hq
    have he : value.log2 = (value / 2).log2 + 1 := by
      rw [Nat.log2_def, ite_eq_left htwo]
    rw [he]
    simp only [Nat.pow_succ] at hu ⊢
    omega
  · have h1 : value = 1 := by omega
    subst value
    decide
decreasing_by exact Nat.log2_terminates _ htwo

theorem power_two_monotone (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    subst a
    decide
  | succ b ih =>
    by_cases he : a = b + 1
    · subst a; exact Nat.le_refl _
    · have hab : a ≤ b := by omega
      have hp := ih hab
      simp only [Nat.pow_succ]
      omega

/-- Number of bits needed to represent every value from zero through `cap`. -/
abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

theorem registerWidth_capacity (cap : Nat) : cap < 2 ^ registerWidth cap := by
  by_cases hc : cap = 0
  · subst cap; decide
  · simp only [registerWidth, hc, ↓reduceIte]
    exact (log2_power_bracket cap (by omega)).2

theorem registerWidth_least (cap width : Nat) (h : cap < 2 ^ width) :
    registerWidth cap ≤ width := by
  by_cases hc : cap = 0
  · simp [registerWidth, hc]
  · have hl := (log2_power_bracket cap (by omega)).1
    by_cases hle : registerWidth cap ≤ width
    · exact hle
    · have hw : width ≤ cap.log2 := by simp [registerWidth, hc] at hle; omega
      have hp := power_two_monotone width cap.log2 hw
      omega

/-- Empty and nonempty relaxed registers share a total interface. -/
def boundedValue : (cap : Nat) → Assignment (registerWidth cap) → Nat
  | 0, _ => 0
  | cap + 1, x => relaxedValue (cap + 1).log2 (cap + 1)
      (x ⟨0, by simp [registerWidth]⟩,
       fun i => x ⟨i.val + 1, by simp [registerWidth]⟩)

theorem boundedValue_bound (cap : Nat) (x : Assignment (registerWidth cap)) :
    boundedValue cap x ≤ cap := by
  cases cap with
  | zero => simp [boundedValue]
  | succ cap =>
    have hl := (log2_power_bracket (cap + 1) (by omega)).1
    exact relaxedValue_bound _ _ (by omega) _

theorem boundedValue_covers (cap value : Nat) (hv : value ≤ cap) :
    ∃ x : Assignment (registerWidth cap), boundedValue cap x = value := by
  cases cap with
  | zero =>
    have hz : value = 0 := by omega
    exact ⟨Fin.elim0, by simp [boundedValue, hz]⟩
  | succ cap =>
    obtain ⟨hl, hu⟩ := log2_power_bracket (cap + 1) (by omega)
    obtain ⟨⟨top, tail⟩, ht⟩ := relaxedValue_covers (cap + 1).log2
      (cap + 1) value (by omega) (by omega) hv
    let x : Assignment (registerWidth (cap + 1)) := fun i =>
      if hz : i.val = 0 then top else
        tail ⟨i.val - 1, by
          have hi := i.isLt
          simp only [registerWidth, Nat.succ_ne_zero, ↓reduceIte] at hi
          omega⟩
    refine ⟨x, ?_⟩
    simpa [boundedValue, x] using ht

theorem boundedValue_exact_range (cap value : Nat) :
    (∃ x : Assignment (registerWidth cap), boundedValue cap x = value) ↔ value ≤ cap := by
  constructor
  · rintro ⟨x, hx⟩
    rw [← hx]
    exact boundedValue_bound cap x
  · exact boundedValue_covers cap value

/-- Integer ceiling of the base-two logarithm, characterized below by capacity. -/
def ceilLog2 (value : Nat) : Nat := registerWidth (value - 1)

theorem ceilLog2_capacity (value : Nat) : value ≤ 2 ^ ceilLog2 value := by
  have h := registerWidth_capacity (value - 1)
  unfold ceilLog2
  omega

theorem ceilLog2_least (value width : Nat) (h : value ≤ 2 ^ width) :
    ceilLog2 value ≤ width := by
  have hp := power_two_positive width
  exact registerWidth_least (value - 1) width (by omega)

theorem floor_ceil_range_count (span : Nat) (hs : 0 < span) :
    ceilLog2 (span + 1) - 1 = span.log2 := by
  simp [ceilLog2, registerWidth, Nat.ne_of_gt hs]

end CryptoQUBO
