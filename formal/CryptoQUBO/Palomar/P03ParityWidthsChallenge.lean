module
public import Std

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- A split counts the shared marker in both the emitted and residual rows. -/
def cappedParityWidths (limit : Nat) (valid : 3≤limit) (weight : Nat) : List Nat :=
  if active : limit<weight then limit::cappedParityWidths limit valid (weight-limit+2) else [weight]
termination_by weight
decreasing_by omega

theorem capped_parity_widths_bounded (limit : Nat) (valid : 3≤limit) (weight : Nat) :
    ∀ width∈cappedParityWidths limit valid weight,width≤limit := by
  induction weight using Nat.strongRecOn with
  | ind weight ih =>
    intro width member
    rw [cappedParityWidths] at member
    by_cases active : limit < weight
    · simp only [dite_eq_left active, List.mem_cons] at member
      rcases member with rfl | inTail
      · exact Nat.le_refl _
      · exact ih (weight - limit + 2) (by omega) width inTail
    · simp only [dite_eq_right active, List.mem_singleton] at member
      omega

end CryptoQUBO
