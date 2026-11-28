module
public import CryptoQUBO.Basic
@[expose] public section

namespace CryptoQUBO

def rosenberg (a b s : Bool) : Int :=
  3 * bit s + bit a * bit b - 2 * bit a * bit s - 2 * bit b * bit s

theorem rosenberg_correct (a b s : Bool) :
    0 ≤ rosenberg a b s ∧ (rosenberg a b s = 0 ↔ s = (a && b)) := by
  cases a <;> cases b <;> cases s <;> decide

theorem rosenberg_strong (a b s : Bool) (h : s ≠ (a && b)) :
    rosenberg a b (a && b) < rosenberg a b s := by
  cases a <;> cases b <;> cases s <;> simp_all [rosenberg, bit]

def orPenalty (a b s : Bool) : Int := rosenberg (!a) (!b) (!s)

theorem orPenalty_correct (a b s : Bool) :
    0 ≤ orPenalty a b s ∧ (orPenalty a b s = 0 ↔ s = (a || b)) := by
  cases a <;> cases b <;> cases s <;> decide

/-- Current ksat_qubo.py's documented positive 3-clause formula. -/
def clause3 (a b c s : Bool) : Int :=
  1 - bit c + bit a * bit b - bit a * bit s - bit b * bit s + bit c * bit s

def clause3Cost (a b c : Bool) : Int := if a || b || c then 0 else 1

theorem clause3_exact (a b c s : Bool) :
    clause3Cost a b c ≤ clause3 a b c s ∧
    clause3 a b c (a || b) = clause3Cost a b c := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

/-- An explicit weak-witness example: both auxiliary values attain zero. -/
theorem clause3_weak_example :
    clause3 false true true false = 0 ∧ clause3 false true true true = 0 := by decide

def positiveCubic (a b c s : Bool) : Int :=
  bit a * bit b + bit a * bit c + bit b * bit c +
    bit s * (1 - bit a - bit b - bit c)

theorem positiveCubic_exact (a b c s : Bool) :
    bit a * bit b * bit c ≤ positiveCubic a b c s ∧
    positiveCubic a b c ((a && b) || (a && c) || (b && c)) = bit a * bit b * bit c := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

def negativeCubic (a b c s : Bool) : Int :=
  bit s * (2 - bit a - bit b - bit c)

theorem negativeCubic_exact (a b c s : Bool) :
    -(bit a * bit b * bit c) ≤ negativeCubic a b c s ∧
    negativeCubic a b c (a && b && c) = -(bit a * bit b * bit c) := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

/-- Adding a forced-zero auxiliary to a trivial relation still gives a unique witness.
    Thus witness uniqueness cannot establish auxiliary minimality. -/
theorem redundant_unique_witness {X : Type} :
    UniqueZeroWitness (fun (_ : X) (s : Bool) => bit s)
      (fun _ => True) (fun _ => false) := by
  intro x s
  cases s <;> simp [bit]

theorem trivial_no_auxiliary {X : Type} :
    Encodes (fun (_ : X) (_ : Unit) => (0 : Int)) (fun _ => True) := by
  refine ⟨?_, ?_⟩
  · intro x a; exact Int.le_refl 0
  · intro x; simp

end CryptoQUBO
