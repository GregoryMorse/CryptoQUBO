module
public import CryptoQUBO.TernaryLowerBound
@[expose] public section
namespace CryptoQUBO
abbrev TernaryMask := Fin 256

def ternaryInputIndex (a b c : Bool) : Nat :=
  (if a then 4 else 0)+(if b then 2 else 0)+(if c then 1 else 0)

def ternaryTruth (mask : TernaryMask) (a b c : Bool) : Bool :=
  mask.val.testBit (ternaryInputIndex a b c)

def ternaryFalseCount (indices : List Nat) (mask : TernaryMask) : Int :=
  (indices.map (fun i => if mask.val.testBit i then 0 else 1)).sum

def ternaryFalseEven (mask : TernaryMask) : Int := ternaryFalseCount [0,3,5,6] mask
def ternaryFalseOdd (mask : TernaryMask) : Int := ternaryFalseCount [1,2,4,7] mask

def ternaryNeedsAuxiliary (mask : TernaryMask) : Prop :=
  (ternaryFalseEven mask = 0 ∨ ternaryFalseOdd mask = 0) ∧ mask.val ≠ 255

instance (mask : TernaryMask) : Decidable (ternaryNeedsAuxiliary mask) := by
  unfold ternaryNeedsAuxiliary
  infer_instance

def ternaryNoAuxiliary (mask : TernaryMask) : Prop :=
  ∃ q : Quadratic 3,
    (∀ a b c, 0 ≤ q.eval (ternaryAssignment a b c)) ∧
    (∀ a b c, q.eval (ternaryAssignment a b c) = 0 ↔ ternaryTruth mask a b c = true)

def ternaryTarget (mask : TernaryMask) (a b c : Bool) : Int :=
  if ternaryTruth mask a b c then 0
  else if ternaryParity a b c then ternaryFalseEven mask else ternaryFalseOdd mask

/-- Quadratic interpolation with third cube difference zero. -/
def ternaryZeroAuxiliaryQubo (mask : TernaryMask) : Quadratic 3 where
  constant := ternaryTarget mask false false false
  linear := fun i =>
    (if i.val = 0 then ternaryTarget mask true false false
     else if i.val = 1 then ternaryTarget mask false true false
     else ternaryTarget mask false false true) - ternaryTarget mask false false false
  pair := fun i j =>
    if i.val = 0 ∧ j.val = 1 then
      ternaryTarget mask true true false - ternaryTarget mask true false false -
        ternaryTarget mask false true false + ternaryTarget mask false false false
    else if i.val = 0 ∧ j.val = 2 then
      ternaryTarget mask true false true - ternaryTarget mask true false false -
        ternaryTarget mask false false true + ternaryTarget mask false false false
    else if i.val = 1 ∧ j.val = 2 then
      ternaryTarget mask false true true - ternaryTarget mask false true false -
        ternaryTarget mask false false true + ternaryTarget mask false false false
    else 0

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_zero_auxiliary_certificate (mask : TernaryMask)
    (hmask : ¬ ternaryNeedsAuxiliary mask) (a b c : Bool) :
    0 ≤ (ternaryZeroAuxiliaryQubo mask).eval (ternaryAssignment a b c) ∧
      ((ternaryZeroAuxiliaryQubo mask).eval (ternaryAssignment a b c) = 0 ↔
        ternaryTruth mask a b c = true) := by
  have h : ∀ mask : TernaryMask, ¬ ternaryNeedsAuxiliary mask → ∀ a b c : Bool,
    0 ≤ (ternaryZeroAuxiliaryQubo mask).eval (ternaryAssignment a b c) ∧
      ((ternaryZeroAuxiliaryQubo mask).eval (ternaryAssignment a b c) = 0 ↔
        ternaryTruth mask a b c = true) := by decide
  exact h mask hmask a b c

def ternaryCoveredParity (mask : TernaryMask) : Bool :=
  if ternaryFalseEven mask = 0 then false else true

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_required_parity_cover (mask : TernaryMask)
    (hmask : ternaryNeedsAuxiliary mask) (a b c : Bool)
    (hparity : ternaryParity a b c = ternaryCoveredParity mask) :
    ternaryTruth mask a b c = true := by
  have h : ∀ mask : TernaryMask, ternaryNeedsAuxiliary mask → ∀ a b c : Bool,
    ternaryParity a b c = ternaryCoveredParity mask → ternaryTruth mask a b c = true := by decide
  exact h mask hmask a b c hparity

set_option maxRecDepth 8000 in
theorem ternary_required_false_input (mask : TernaryMask)
    (hmask : ternaryNeedsAuxiliary mask) :
    ∃ a b c : Bool, ¬ (ternaryTruth mask a b c = true) := by
  have h : ∀ mask : TernaryMask, ternaryNeedsAuxiliary mask →
    ∃ a b c : Bool, ¬ (ternaryTruth mask a b c = true) := by decide
  exact h mask hmask

theorem ternary_required_no_auxiliary (mask : TernaryMask)
    (hmask : ternaryNeedsAuxiliary mask) : ¬ ternaryNoAuxiliary mask := by
  apply ternary_parity_cover_no_auxiliary
  · exact ⟨ternaryCoveredParity mask,ternary_required_parity_cover mask hmask⟩
  · exact ternary_required_false_input mask hmask

theorem ternary_no_auxiliary_classification (mask : TernaryMask) :
    ternaryNoAuxiliary mask ↔ ¬ ternaryNeedsAuxiliary mask := by
  constructor
  · intro h hmask
    exact ternary_required_no_auxiliary mask hmask h
  · intro hmask
    refine ⟨ternaryZeroAuxiliaryQubo mask,?_,?_⟩
    · intro a b c
      exact (ternary_zero_auxiliary_certificate mask hmask a b c).1
    · intro a b c
      exact (ternary_zero_auxiliary_certificate mask hmask a b c).2

def ternaryAllMasks : List TernaryMask := List.ofFn (fun i : TernaryMask => i)
def ternaryRequiredMasks : List TernaryMask := ternaryAllMasks.filter (fun m => decide (ternaryNeedsAuxiliary m))
def ternaryUnneededMasks : List TernaryMask := ternaryAllMasks.filter (fun m => !decide (ternaryNeedsAuxiliary m))

theorem ternary_mask_enumeration_complete (mask : TernaryMask) :
    mask ∈ ternaryAllMasks := by
  simp only [ternaryAllMasks,List.mem_ofFn]
  exact ⟨mask,rfl⟩

set_option maxRecDepth 8000 in
theorem ternary_mask_enumeration_nodup : ternaryAllMasks.Nodup := by decide
set_option maxRecDepth 8000 in
theorem ternary_required_mask_count : ternaryRequiredMasks.length = 30 := by decide
set_option maxRecDepth 8000 in
theorem ternary_unneeded_mask_count : ternaryUnneededMasks.length = 226 := by decide

theorem ternary_required_mask_membership (mask : TernaryMask) :
    mask ∈ ternaryRequiredMasks ↔ ternaryNeedsAuxiliary mask := by
  simp [ternaryRequiredMasks,ternary_mask_enumeration_complete]

theorem ternary_unneeded_mask_membership (mask : TernaryMask) :
    mask ∈ ternaryUnneededMasks ↔ ternaryNoAuxiliary mask := by
  rw [ternary_no_auxiliary_classification]
  simp [ternaryUnneededMasks,ternary_mask_enumeration_complete]

def ternaryPackBits (v0 v1 v2 v3 v4 v5 v6 v7 : Bool) : Nat := (if v0 then 1 else 0)+(if v1 then 2 else 0)+(if v2 then 4 else 0)+(if v3 then 8 else 0)+(if v4 then 16 else 0)+(if v5 then 32 else 0)+(if v6 then 64 else 0)+(if v7 then 128 else 0)

theorem ternary_packed_bits_bound (v0 v1 v2 v3 v4 v5 v6 v7 : Bool) :
    ternaryPackBits v0 v1 v2 v3 v4 v5 v6 v7 < 256 := by
  have h : ∀ v0 v1 v2 v3 v4 v5 v6 v7 : Bool, ternaryPackBits v0 v1 v2 v3 v4 v5 v6 v7 < 256 := by decide
  exact h v0 v1 v2 v3 v4 v5 v6 v7

def ternaryMaskFromBits (v0 v1 v2 v3 v4 v5 v6 v7 : Bool) : TernaryMask :=
  ⟨ternaryPackBits v0 v1 v2 v3 v4 v5 v6 v7,ternary_packed_bits_bound v0 v1 v2 v3 v4 v5 v6 v7⟩

def ternaryBitLookup (v0 v1 v2 v3 v4 v5 v6 v7 a b c : Bool) : Bool :=
  if a then (if b then (if c then v7 else v6) else (if c then v5 else v4))
  else if b then (if c then v3 else v2) else (if c then v1 else v0)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_mask_bits_inverse (v0 v1 v2 v3 v4 v5 v6 v7 a b c : Bool) :
    ternaryTruth (ternaryMaskFromBits v0 v1 v2 v3 v4 v5 v6 v7) a b c =
      ternaryBitLookup v0 v1 v2 v3 v4 v5 v6 v7 a b c := by
  have h : ∀ v0 v1 v2 v3 v4 v5 v6 v7 a b c : Bool,
    ternaryTruth (ternaryMaskFromBits v0 v1 v2 v3 v4 v5 v6 v7) a b c =
      ternaryBitLookup v0 v1 v2 v3 v4 v5 v6 v7 a b c := by decide
  exact h v0 v1 v2 v3 v4 v5 v6 v7 a b c

def ternaryMaskFromFunction (f : Bool → Bool → Bool → Bool) : TernaryMask :=
  ternaryMaskFromBits
    (f false false false)
    (f false false true)
    (f false true false)
    (f false true true)
    (f true false false)
    (f true false true)
    (f true true false)
    (f true true true)

theorem ternary_function_representation (f : Bool → Bool → Bool → Bool) :
    ∃ mask : TernaryMask, ternaryTruth mask = f := by
  refine ⟨ternaryMaskFromFunction f,?_⟩
  funext a b c
  have h := ternary_mask_bits_inverse
    (f false false false)
    (f false false true)
    (f false true false)
    (f false true true)
    (f true false false)
    (f true false true)
    (f true true false)
    (f true true true)
    a b c
  cases a <;> cases b <;> cases c <;> exact h

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem ternary_mask_function_inverse (mask : TernaryMask) :
    ternaryMaskFromFunction (ternaryTruth mask) = mask := by
  have h : ∀ mask : TernaryMask, ternaryMaskFromFunction (ternaryTruth mask) = mask := by decide
  exact h mask

theorem ternary_mask_function_injective : Function.Injective ternaryTruth := by
  intro a b h
  have h' := congrArg ternaryMaskFromFunction h
  simpa only [ternary_mask_function_inverse] using h'

end CryptoQUBO
