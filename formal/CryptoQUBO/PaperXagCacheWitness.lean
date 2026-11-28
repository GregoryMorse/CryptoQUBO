module
public import CryptoQUBO.XagFactoredProgram
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Fill disjoint register locations while retaining every other physical wire. -/
theorem paper_assignment_injective_extension {α : Type} {n : Nat}
    (loc : α → Fin n) (hinj : ∀ s t, loc s=loc t → s=t)
    (value : α → Bool) (base : Assignment n) :
    ∃ z : Assignment n, (∀ s, z (loc s)=value s) ∧
      (∀ i, (∀ s, loc s≠i) → z i=base i) := by
  classical
  let z : Assignment n := fun i =>
    if h : ∃ s, loc s=i then value (Classical.choose h) else base i
  refine ⟨z,?_,?_⟩
  · intro s
    have h : ∃ t, loc t=loc s := ⟨s,rfl⟩
    change (if h : ∃ t, loc t=loc s then value (Classical.choose h) else base (loc s))=value s
    rw [dite_eq_left h]
    exact congrArg value (hinj _ _ (Classical.choose_spec h))
  · intro i hi
    have h : ¬ ∃ s, loc s=i := by
      rintro ⟨s,hs⟩
      exact hi s hs
    exact dite_eq_right h

/-- Simultaneously materialize every factor's parity with fresh binary registers.
    The supports may overlap each other; only register addresses must be fresh. -/
theorem paper_xag_cache_register_extension {n k : Nat}
    (f : Fin k → XagMaterializedFactor n)
    (hinj : ∀ s t : (i : Fin k) × Fin (registerWidth ((f i).support.length/2)),
      (f s.1).quotient s.2=(f t.1).quotient t.2 → s=t)
    (hfresh : ∀ (i : Fin k) j, j ∈ (f i).support →
      ∀ (a : Fin k) b, (f a).quotient b≠j)
    (base : Assignment n) :
    ∃ z : Assignment n,
      (∀ j, (∀ (a : Fin k) b, (f a).quotient b≠j) → z j=base j) ∧
      (∀ i, affineEval (xagFactorAffine (f i)) z=0 ∨
        affineEval (xagFactorAffine (f i)) z=1) := by
  classical
  have hw : ∀ i : Fin k, ∃ s : Assignment (registerWidth ((f i).support.length/2)),
      adjacentPenalty (xagMaterializedValue (xagSupportPopulation (f i).support base : Int)
        (binaryValue (registerWidth ((f i).support.length/2)) s) (f i).constant) 0=0 := by
    intro i
    obtain ⟨s,hs,_⟩ := xag_materialized_register_witness (f i).support.length
      (xagSupportPopulation (f i).support base)
      (xag_support_population_bound _ _) (f i).constant
    exact ⟨s,hs⟩
  let loc := fun s : (i : Fin k) × Fin (registerWidth ((f i).support.length/2)) =>
    (f s.1).quotient s.2
  let value := fun s : (i : Fin k) × Fin (registerWidth ((f i).support.length/2)) =>
    (Classical.choose (hw s.1)) s.2
  obtain ⟨z,hz,hkeep⟩ := paper_assignment_injective_extension loc hinj value base
  refine ⟨z,?_,?_⟩
  · intro j hj
    exact hkeep j (fun s => hj s.1 s.2)
  · intro i
    have hpop : xagSupportPopulation (f i).support z=
        xagSupportPopulation (f i).support base := by
      unfold xagSupportPopulation
      congr 1
      apply List.map_congr_left
      intro j hj
      exact congrArg natBit (hkeep j (fun s => hfresh i j hj s.1 s.2))
    have hbits : (fun b => z ((f i).quotient b))=Classical.choose (hw i) := by
      funext b
      exact hz ⟨i,b⟩
    have hguard := Classical.choose_spec (hw i)
    rw [xag_factor_affine_eval,xagFactorValue,xagFactorQuotient,hpop,hbits]
    have hb := (adjacentPenalty_zero_iff _ 0).mp hguard
    simpa using hb

end CryptoQUBO
