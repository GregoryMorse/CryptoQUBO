module
public import CryptoQUBO.Basic
@[expose] public section

namespace CryptoQUBO

def squarePenalty (population target : Int) : Int := (population - target) ^ 2

theorem squarePenalty_nonnegative (p t : Int) : 0 ≤ squarePenalty p t :=
  Int.sq_nonneg _

theorem squarePenalty_zero_iff (p t : Int) : squarePenalty p t = 0 ↔ p = t := by
  simp only [squarePenalty, Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_eq_zero]
  omega

def adjacentPenalty (population target : Int) : Int :=
  (population - target) * (population - target - 1)

theorem adjacentPenalty_nonnegative (p t : Int) : 0 ≤ adjacentPenalty p t := by
  unfold adjacentPenalty
  by_cases h : 0 ≤ p - t
  · by_cases hz : p - t = 0
    · simp [hz]
    · exact Int.mul_nonneg h (by omega)
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

theorem adjacentPenalty_zero_iff (p t : Int) :
    adjacentPenalty p t = 0 ↔ p = t ∨ p = t + 1 := by
  simp only [adjacentPenalty, Int.mul_eq_zero]
  omega

/-- Integer-target primitive for Eq. (13); finite binary register coverage is separate. -/
theorem odd_square_encoding :
    Encodes (fun p t : Int => squarePenalty p (1 + 2 * t)) (fun p => p % 2 = 1) := by
  refine ⟨fun p t => squarePenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨t, ht⟩
    have := (squarePenalty_zero_iff _ _).mp ht
    omega
  · intro hp
    refine ⟨p / 2, (squarePenalty_zero_iff _ _).mpr ?_⟩
    omega

theorem even_square_encoding :
    Encodes (fun p t : Int => squarePenalty p (2 * t)) (fun p => p % 2 = 0) := by
  refine ⟨fun p t => squarePenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨t, ht⟩
    have := (squarePenalty_zero_iff _ _).mp ht
    omega
  · intro hp
    refine ⟨p / 2, (squarePenalty_zero_iff _ _).mpr ?_⟩
    omega

/-- Closed range coverage by adjacent integer roots, including both endpoints. -/
theorem range_adjacent_coverage (p l h : Int) (hlh : l < h) :
    (∃ t, l ≤ t ∧ t < h ∧ adjacentPenalty p t = 0) ↔ l ≤ p ∧ p ≤ h := by
  constructor
  · rintro ⟨t, ht, hth, hz⟩
    have := (adjacentPenalty_zero_iff p t).mp hz
    omega
  · rintro ⟨hlp, hph⟩
    by_cases hp : p = h
    · refine ⟨h - 1, by omega, by omega, ?_⟩
      exact (adjacentPenalty_zero_iff _ _).mpr (Or.inr (by omega))
    · exact ⟨p, hlp, by omega, (adjacentPenalty_zero_iff _ _).mpr (Or.inl rfl)⟩

theorem squarePenalty_symmetric (p t : Int) : squarePenalty p t = squarePenalty t p := by
  have h : p - t = -(t - p) := by omega
  unfold squarePenalty
  rw [h]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.neg_mul, Int.mul_neg, Int.neg_neg]

end CryptoQUBO
