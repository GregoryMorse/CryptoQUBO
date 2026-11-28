module
public import CryptoQUBO.Basic
@[expose] public section
namespace CryptoQUBO
def publishedOr (population t : Int) : Int :=
  (population - (2 * t - 1)) * (population - (2 * t - 2))
theorem published_or_false_zero :
    publishedOr 0 1 = 0 ∧ ¬ ((0 : Int) > 0) := by decide
def publishedAlternativeOr (p : Int) (a b c : Bool) : Int :=
  (p - (5 * bit c + 3 * bit b + 2 * bit a)) *
  (p - (5 * bit c + 2 * bit b + bit a + 1))
theorem published_alternative_or_false_zero :
    publishedAlternativeOr 0 false false false = 0 ∧ ¬ ((0 : Int) > 0) := by decide
theorem published_implication_sum_counterexample :
    (false || !false) = true ∧
    (1 - bit false) * (1 - bit false) ≠ 0 := by decide
theorem published_implication_wrong_zero :
    (false || !true) = false ∧
    (1 - bit false) * (1 - bit true) = 0 := by decide
theorem published_table_or_counterexample :
    (0 : Int) ≤ 0 ∧ (0 : Int) ≤ 1 ∧ ¬ ((0 : Int) > 0) := by decide

/-- Eqs. (23)--(24), T=3, Nsubs=1, L=0, H=2, highest bit true.
    Population three is realizable on three input bits but violates the range. -/
theorem published_range_upper_false_zero :
    ((3 : Int) - (0 + (2 - 0) * bit true)) *
      (3 - (0 + (2 - 0) * bit true + 1)) = 0 ∧
    ¬ ((0 : Int) ≤ 3 ∧ (3 : Int) ≤ 2) := by decide
def implicationSum (population : Int) (r : Bool) : Int := (1 - bit r) * population
theorem implicationSum_correct (p : Int) (hp : 0 ≤ p) (r : Bool) :
    0 ≤ implicationSum p r ∧
    (implicationSum p r = 0 ↔ r = true ∨ p = 0) := by
  cases r <;> simp_all [implicationSum, bit]
end CryptoQUBO
