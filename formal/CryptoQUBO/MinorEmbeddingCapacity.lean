module
public import Mathlib.Data.Fintype.Card
public import Mathlib.Data.Set.Disjoint
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO

/-- The capacity bound for direct minor embedding uses just the nonempty and
pairwise disjoint branch sets. Connectivity and edge realization can only
further restrict an embedding. -/
theorem direct_minor_embedding_card_le
    {Logical Physical : Type*} [Fintype Logical] [Fintype Physical]
    (branch : Logical → Set Physical)
    (hne : ∀ v, (branch v).Nonempty)
    (hdisjoint : Pairwise fun u v => Disjoint (branch u) (branch v)) :
    Fintype.card Logical ≤ Fintype.card Physical := by
  let pick := fun v => Classical.choose (hne v)
  have hpick : ∀ v, pick v ∈ branch v := fun v => Classical.choose_spec (hne v)
  apply Fintype.card_le_of_injective pick
  intro u v he
  by_cases huv : u = v
  · exact huv
  · exact False.elim (Set.disjoint_left.mp (hdisjoint huv) (hpick u) (he.symm ▸ hpick v))

/-- At the documented Pegasus Advantage fabrication capacity, the reported
logical dimension precludes direct unreduced minor embedding. The dimensions
here are the operands of the comparison, supplied by the cited sources. -/
theorem direct_minor_embedding_29330_exceeds_5640
    (branch : Fin 29330 → Set (Fin 5640))
    (hne : ∀ v, (branch v).Nonempty) :
    ¬ Pairwise fun u v => Disjoint (branch u) (branch v) := by
  intro hdisjoint
  have h : 29330 ≤ 5640 := by
    simpa only [Fintype.card_fin] using direct_minor_embedding_card_le branch hne hdisjoint
  exact (by decide : ¬29330 ≤ 5640) h

end CryptoQUBO
