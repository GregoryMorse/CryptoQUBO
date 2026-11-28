module
public import Std
@[expose] public section

/-! Shared semantics for both manuscripts. All energies retain their constant offset.
    Existence of a zero-energy auxiliary assignment is distinct from uniqueness,
    exact MaxSAT cost preservation, and minimal auxiliary count. -/
namespace CryptoQUBO

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

/-- An explicitly quadratic integer polynomial, in upper-triangular coefficient order. -/
structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

/-- SAT semantics: nonnegative everywhere and a zero witness exactly on satisfying inputs. -/
structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

/-- Unique zero witnesses, without asserting minimality of the auxiliary space. -/
def UniqueZeroWitness {X A : Type} (energy : X → A → Int)
    (relation : X → Prop) (witness : X → A) : Prop :=
  ∀ x a, energy x a = 0 ↔ relation x ∧ a = witness x

/-- Strong substitution includes strict separation even on unsatisfying inputs. -/
def StrongSubstitution {X A : Type} (energy : X → A → Int) (witness : X → A) : Prop :=
  ∀ x a, a ≠ witness x → energy x (witness x) < energy x a

/-- The exact projected objective; this is stronger than preservation of SAT solutions. -/
structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x

theorem uniqueZeroWitness_encodes {X A : Type} {energy : X → A → Int}
    {relation : X → Prop} {witness : X → A}
    (hn : Nonnegative energy) (hu : UniqueZeroWitness energy relation witness) :
    Encodes energy relation := by
  refine ⟨hn, ?_⟩
  intro x
  constructor
  · rintro ⟨a, ha⟩
    exact ((hu x a).mp ha).1
  · intro hx
    exact ⟨witness x, (hu x (witness x)).mpr ⟨hx, rfl⟩⟩

theorem bit_nonnegative (b : Bool) : 0 ≤ bit b := by cases b <;> decide

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

end CryptoQUBO
