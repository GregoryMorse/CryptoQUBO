module
public import CryptoQUBO.OlderTableCore
@[expose] public section
namespace CryptoQUBO

def ternaryUnitCost (mask : TernaryMask) (a b c : Bool) : Int :=
  if ternaryTruth mask a b c then 0 else 1

def ternaryMobiusConstant (mask : TernaryMask) : Int :=
  ternaryUnitCost mask false false false

def ternaryMobiusA (mask : TernaryMask) : Int :=
  ternaryUnitCost mask true false false - ternaryMobiusConstant mask
def ternaryMobiusB (mask : TernaryMask) : Int :=
  ternaryUnitCost mask false true false - ternaryMobiusConstant mask
def ternaryMobiusC (mask : TernaryMask) : Int :=
  ternaryUnitCost mask false false true - ternaryMobiusConstant mask

def ternaryMobiusAB (mask : TernaryMask) : Int :=
  ternaryUnitCost mask true true false - ternaryUnitCost mask true false false -
    ternaryUnitCost mask false true false + ternaryMobiusConstant mask
def ternaryMobiusAC (mask : TernaryMask) : Int :=
  ternaryUnitCost mask true false true - ternaryUnitCost mask true false false -
    ternaryUnitCost mask false false true + ternaryMobiusConstant mask
def ternaryMobiusBC (mask : TernaryMask) : Int :=
  ternaryUnitCost mask false true true - ternaryUnitCost mask false true false -
    ternaryUnitCost mask false false true + ternaryMobiusConstant mask
def ternaryMobiusABC (mask : TernaryMask) : Int :=
  ternaryUnitCost mask true true true - ternaryUnitCost mask true true false -
    ternaryUnitCost mask true false true - ternaryUnitCost mask false true true +
    ternaryUnitCost mask true false false + ternaryUnitCost mask false true false +
    ternaryUnitCost mask false false true - ternaryMobiusConstant mask

/-- Replace ab and abc by s and sc, adding three times the Rosenberg penalty. -/
def ternaryStrongAndQubo (mask : TernaryMask) : Quadratic 4 where
  constant := ternaryMobiusConstant mask
  linear := fun i =>
    if i.val = 0 then ternaryMobiusA mask
    else if i.val = 1 then ternaryMobiusB mask
    else if i.val = 2 then ternaryMobiusC mask
    else ternaryMobiusAB mask + 9
  pair := fun i j =>
    if i.val = 0 ∧ j.val = 1 then 3
    else if i.val = 0 ∧ j.val = 2 then ternaryMobiusAC mask
    else if i.val = 1 ∧ j.val = 2 then ternaryMobiusBC mask
    else if i.val = 0 ∧ j.val = 3 then -6
    else if i.val = 1 ∧ j.val = 3 then -6
    else if i.val = 2 ∧ j.val = 3 then ternaryMobiusABC mask
    else 0

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_strong_and_certificate (mask : TernaryMask) (a b c s : Bool) :
    ternaryUnitCost mask a b c ≤ (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c (a && b)) = ternaryUnitCost mask a b c ∧
    (s ≠ (a && b) →
      ternaryUnitCost mask a b c < (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c s)) := by
  have h : ∀ mask : TernaryMask, ∀ a b c s : Bool,
    ternaryUnitCost mask a b c ≤ (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c (a && b)) = ternaryUnitCost mask a b c ∧
    (s ≠ (a && b) →
      ternaryUnitCost mask a b c < (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment a b c s)) := by decide
  exact h mask a b c s

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_strong_and_coefficient_bound (mask : TernaryMask) :
    quboCoefficientBound (ternaryStrongAndQubo mask) ≤ 11 ∧
      0 ≤ (ternaryStrongAndQubo mask).constant ∧ (ternaryStrongAndQubo mask).constant ≤ 1 := by
  have h : ∀ mask : TernaryMask,
    quboCoefficientBound (ternaryStrongAndQubo mask) ≤ 11 ∧
      0 ≤ (ternaryStrongAndQubo mask).constant ∧ (ternaryStrongAndQubo mask).constant ≤ 1 := by decide
  exact h mask

theorem ternary_strong_and_realizes_cost (mask : TernaryMask) :
    RealizesCost (ternaryTableEnergy (ternaryStrongAndQubo mask))
      (fun x => ternaryUnitCost mask x.1 x.2.1 x.2.2) := by
  refine ⟨?_,?_⟩
  · intro x s
    exact (ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 s).1
  · intro x
    exact ⟨x.1 && x.2.1,(ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 false).2.1⟩

theorem ternary_strong_and_substitution (mask : TernaryMask) :
    StrongSubstitution (ternaryTableEnergy (ternaryStrongAndQubo mask))
      (fun x => x.1 && x.2.1) := by
  intro x s hs
  change (ternaryStrongAndQubo mask).eval
      (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 (x.1 && x.2.1)) <
    (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 s)
  rw [(ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 s).2.1]
  exact (ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 s).2.2 hs

theorem ternary_strong_and_encodes (mask : TernaryMask) :
    Encodes (ternaryTableEnergy (ternaryStrongAndQubo mask))
      (ternaryTablePredicate (ternaryTruth mask)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 s)
    have h := (ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 s).1
    have hn : 0 ≤ ternaryUnitCost mask x.1 x.2.1 x.2.2 := by
      unfold ternaryUnitCost
      split <;> omega
    omega
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      have h := (ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 s).1
      change (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 s) = 0 at hs
      unfold ternaryTablePredicate
      cases hp : ternaryTruth mask x.1 x.2.1 x.2.2 <;>
        simp [ternaryUnitCost,hp] at h ⊢ <;> omega
    · intro hp
      refine ⟨x.1 && x.2.1,?_⟩
      change (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 (x.1 && x.2.1)) = 0
      rw [(ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 false).2.1]
      simp [ternaryUnitCost,ternaryTablePredicate] at hp ⊢
      exact hp

theorem ternary_strong_and_unique_zero (mask : TernaryMask) :
    UniqueZeroWitness (ternaryTableEnergy (ternaryStrongAndQubo mask))
      (ternaryTablePredicate (ternaryTruth mask)) (fun x => x.1 && x.2.1) := by
  intro x s
  constructor
  · intro hs
    have hp := ((ternary_strong_and_encodes mask).zero_iff x).mp ⟨s,hs⟩
    refine ⟨hp,?_⟩
    by_cases he : s = (x.1 && x.2.1)
    · exact he
    · have hlt := ternary_strong_and_substitution mask x s he
      have hn := (ternary_strong_and_encodes mask).nonnegative x (x.1 && x.2.1)
      change ternaryTableEnergy (ternaryStrongAndQubo mask) x (x.1 && x.2.1) <
        ternaryTableEnergy (ternaryStrongAndQubo mask) x s at hlt
      omega
  · rintro ⟨hp,rfl⟩
    change (ternaryStrongAndQubo mask).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 (x.1 && x.2.1)) = 0
    rw [(ternary_strong_and_certificate mask x.1 x.2.1 x.2.2 false).2.1]
    simp [ternaryUnitCost,ternaryTablePredicate] at hp ⊢
    exact hp

end CryptoQUBO
