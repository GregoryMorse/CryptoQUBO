module
public import CryptoQUBO.TernaryClassification
@[expose] public section
namespace CryptoQUBO

def olderTruthIndexPoint (i : Fin 8) : Bool × Bool × Bool :=
  match i.val with
  | 0 => (false,false,false)
  | 1 => (false,false,true)
  | 2 => (false,true,false)
  | 3 => (false,true,true)
  | 4 => (true,false,false)
  | 5 => (true,false,true)
  | 6 => (true,true,false)
  | _ => (true,true,true)

def olderTruthIndex (f : Bool → Bool → Bool → Bool) : Nat :=
  (List.ofFn fun i : Fin 8 =>
    let p := olderTruthIndexPoint i
    2^ternaryInputIndex p.1 p.2.1 p.2.2 * (if f p.1 p.2.1 p.2.2 then 1 else 0)).sum

theorem older_truth_index_weight (w : Nat) (b : Bool) :
    w*(if b then 1 else 0)=(if b then w else 0) := by
  cases b <;> simp

theorem older_truth_index_expanded (f : Bool → Bool → Bool → Bool) :
    olderTruthIndex f =
      (if f false false false then 1 else 0)+
      (if f false false true then 2 else 0)+
      (if f false true false then 4 else 0)+
      (if f false true true then 8 else 0)+
      (if f true false false then 16 else 0)+
      (if f true false true then 32 else 0)+
      (if f true true false then 64 else 0)+
      (if f true true true then 128 else 0) := by
  simp [olderTruthIndex,olderTruthIndexPoint,ternaryInputIndex,
    List.ofFn_succ,List.ofFn_zero,older_truth_index_weight]
  omega

theorem older_truth_index_eq_mask_from_function (f : Bool → Bool → Bool → Bool) :
    olderTruthIndex f=(ternaryMaskFromFunction f).val := by
  rw [older_truth_index_expanded]
  rfl

theorem older_truth_index_bound (f : Bool → Bool → Bool → Bool) :
    olderTruthIndex f<256 := by
  rw [older_truth_index_eq_mask_from_function]
  exact (ternaryMaskFromFunction f).isLt

theorem older_truth_index_decode (f : Bool → Bool → Bool → Bool) (a b c : Bool) :
    (olderTruthIndex f).testBit (ternaryInputIndex a b c)=f a b c := by
  rw [older_truth_index_eq_mask_from_function]
  have h := ternary_mask_bits_inverse
    (f false false false) (f false false true) (f false true false) (f false true true)
    (f true false false) (f true false true) (f true true false) (f true true true) a b c
  change ternaryTruth (ternaryMaskFromFunction f) a b c=_
  cases a <;> cases b <;> cases c <;> exact h

theorem older_truth_index_injective : Function.Injective olderTruthIndex := by
  intro f g h
  funext a b c
  have he := congrArg (fun i : Nat => i.testBit (ternaryInputIndex a b c)) h
  simpa only [older_truth_index_decode] using he

theorem older_truth_index_full_range (mask : TernaryMask) :
    olderTruthIndex (ternaryTruth mask)=mask.val := by
  rw [older_truth_index_eq_mask_from_function,ternary_mask_function_inverse]

theorem older_truth_index_boundary_and_or :
    olderTruthIndex (fun _ _ _ => false)=0 ∧
    olderTruthIndex (fun _ _ _ => true)=255 ∧
    olderTruthIndex (fun a b c => a || b || c)=254 := by decide

def olderTruthDependsA (mask : TernaryMask) : Bool :=
  decide (∃ a b c : Bool, ternaryTruth mask (!a) b c≠ternaryTruth mask a b c)

def olderTruthDependsB (mask : TernaryMask) : Bool :=
  decide (∃ a b c : Bool, ternaryTruth mask a (!b) c≠ternaryTruth mask a b c)

def olderTruthDependsC (mask : TernaryMask) : Bool :=
  decide (∃ a b c : Bool, ternaryTruth mask a b (!c)≠ternaryTruth mask a b c)

def olderTruthEffectiveArity (mask : TernaryMask) : Nat :=
  (if olderTruthDependsA mask then 1 else 0)+
  (if olderTruthDependsB mask then 1 else 0)+
  (if olderTruthDependsC mask then 1 else 0)

def olderTruthEffectiveCount (n : Nat) : Nat :=
  ((List.ofFn fun mask : TernaryMask => mask).filter
    (fun mask => decide (olderTruthEffectiveArity mask=n))).length

theorem older_truth_effective_arity_bound (mask : TernaryMask) :
    olderTruthEffectiveArity mask≤3 := by
  cases ha : olderTruthDependsA mask <;>
    cases hb : olderTruthDependsB mask <;>
    cases hc : olderTruthDependsC mask <;>
    simp [olderTruthEffectiveArity,ha,hb,hc]

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem older_truth_zero_arity_iff_constant :
    ∀ mask : TernaryMask, olderTruthEffectiveArity mask=0 ↔
      (∀ a b c : Bool, ternaryTruth mask a b c=false) ∨
      (∀ a b c : Bool, ternaryTruth mask a b c=true) := by decide

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem older_truth_effective_arity_counts :
    olderTruthEffectiveCount 0=2 ∧ olderTruthEffectiveCount 1=6 ∧
    olderTruthEffectiveCount 2=30 ∧ olderTruthEffectiveCount 3=218 := by decide

theorem older_truth_effective_arity_total :
    olderTruthEffectiveCount 0+olderTruthEffectiveCount 1+
      olderTruthEffectiveCount 2+olderTruthEffectiveCount 3=256 := by
  rcases older_truth_effective_arity_counts with ⟨h0,h1,h2,h3⟩
  omega

theorem older_truth_index_point_order :
    ∀ i : Fin 8, ternaryInputIndex
      (olderTruthIndexPoint i).1 (olderTruthIndexPoint i).2.1
      (olderTruthIndexPoint i).2.2=i.val := by decide

theorem older_truth_index_point_bijective :
    Function.Injective olderTruthIndexPoint ∧
    (∀ p : Bool × Bool × Bool, ∃ i : Fin 8, olderTruthIndexPoint i=p) := by
  constructor
  · intro i j h
    have he := congrArg (fun p : Bool × Bool × Bool => ternaryInputIndex p.1 p.2.1 p.2.2) h
    simp only [older_truth_index_point_order] at he
    exact Fin.ext he
  · rintro ⟨a,b,c⟩
    have h : ∀ a b c : Bool, ∃ i : Fin 8, olderTruthIndexPoint i=(a,b,c) := by decide
    exact h a b c

end CryptoQUBO
