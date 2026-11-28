module
public import CryptoQUBO.ManuscriptRegisters
@[expose] public section
namespace CryptoQUBO

theorem manuscript_register_singleton_boundary :
    ceilLog2 1=0 ∧
    (∀ s : Assignment 0, manuscriptEq14 0 s=1) ∧
    (∀ value : Nat, (∃ s : Assignment 0, manuscriptEq14 0 s=value) ↔ value=1) := by
  refine ⟨rfl,manuscript_eq14_zero_width,?_⟩
  intro value
  constructor
  · rintro ⟨s,hs⟩
    rw [manuscript_eq14_zero_width] at hs
    exact hs.symm
  · intro h
    subst value
    exact ⟨Fin.elim0,manuscript_eq14_zero_width Fin.elim0⟩

end CryptoQUBO
