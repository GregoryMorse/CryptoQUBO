module
public import Std
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

def currentSynthesisStrongPattern {X A : Type} (energy : X → A → Int)
    (relation : X → Prop) (witness : X → A) : Prop :=
  (∀ x, relation x → energy x (witness x) = 0) ∧
  (∀ x a, ¬ (relation x ∧ a = witness x) → 0 < energy x a)

theorem current_synthesis_strong_pattern_encodes {X A : Type}
    (energy : X → A → Int) (relation : X → Prop) (witness : X → A)
    (h : currentSynthesisStrongPattern energy relation witness) :
    Encodes energy relation := by
  classical
  obtain ⟨zero, positive⟩ := h
  constructor
  · intro x a
    by_cases good : relation x ∧ a = witness x
    · simpa only [good.2, zero x good.1] using Int.le_refl 0
    · exact Int.le_of_lt (positive x a good)
  · intro x
    constructor
    · rintro ⟨a, ha⟩
      by_cases hx : relation x
      · exact hx
      · have hp := positive x a (fun good => hx good.1)
        omega
    · intro hx
      exact ⟨witness x, zero x hx⟩

end CryptoQUBO
