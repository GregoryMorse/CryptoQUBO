module
public import CryptoQUBO.CurrentIlpFixedCodeRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

/-- Source order: input linears, input pairs, aux-major cross, aux linears,
aux pairs, offset. Objective/support columns are appended separately as zeros. -/
inductive IlpPackedSlot (n m : Nat) where
  | inputLinear : Fin n → IlpPackedSlot n m
  | inputPair : Fin n → Fin n → IlpPackedSlot n m
  | cross : Fin m → Fin n → IlpPackedSlot n m
  | auxLinear : Fin m → IlpPackedSlot n m
  | auxPair : Fin m → Fin m → IlpPackedSlot n m
  | offset : IlpPackedSlot n m

def ilpPackedSlots (n m : Nat) : List (IlpPackedSlot n m) :=
  List.ofFn IlpPackedSlot.inputLinear ++
  (List.ofFn fun i : Fin n => (List.ofFn fun j : Fin n =>
    if i<j then [IlpPackedSlot.inputPair i j] else []).flatten).flatten ++
  (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n => IlpPackedSlot.cross j i).flatten ++
  List.ofFn IlpPackedSlot.auxLinear ++
  (List.ofFn fun i : Fin m => (List.ofFn fun j : Fin m =>
    if i<j then [IlpPackedSlot.auxPair i j] else []).flatten).flatten ++
  [IlpPackedSlot.offset]

def ilpPackedCoefficient {n m : Nat} (q : Quadratic (n+m)) : IlpPackedSlot n m → Int
  | .inputLinear i => q.linear (i.castAdd m)
  | .inputPair i j => q.pair (i.castAdd m) (j.castAdd m)
  | .cross j i => q.pair (i.castAdd m) (j.natAdd n)
  | .auxLinear j => q.linear (j.natAdd n)
  | .auxPair i j => q.pair (i.natAdd n) (j.natAdd n)
  | .offset => q.constant

def ilpPackedFeature {n m : Nat} (u : Assignment n) (z : Assignment m) : IlpPackedSlot n m → Int
  | .inputLinear i => bit (u i)
  | .inputPair i j => bit (u i)*bit (u j)
  | .cross j i => bit (u i)*bit (z j)
  | .auxLinear j => bit (z j)
  | .auxPair i j => bit (z i)*bit (z j)
  | .offset => 1

def ilpPackedDot (xs ys : List Int) : Int := (List.zipWith (· * ·) xs ys).sum

theorem current_ilp_packed_same_slots {α : Type} (slots : List α) (c f : α → Int) :
    ilpPackedDot (slots.map c) (slots.map f)=(slots.map fun i => c i*f i).sum := by
  induction slots with
  | nil => rfl
  | cons a rest ih => simp [ilpPackedDot]

theorem current_ilp_packed_row_energy {n m : Nat} (q : Quadratic (n+m))
    (u : Assignment n) (z : Assignment m) :
    ilpPackedDot ((ilpPackedSlots n m).map (ilpPackedCoefficient q))
      ((ilpPackedSlots n m).map (ilpPackedFeature u z))=
      q.eval (olderSynthesisJoin u z) := by
  rw [current_ilp_packed_same_slots, ←older_synthesis_feature_dot_eval]
  simp [ilpPackedSlots,List.map_flatten,List.sum_flatten,List.map_ofFn,List.sum_ofFn,
    ilpPackedCoefficient,ilpPackedFeature,olderSynthesisFeatureDot,
    mul_assoc,apply_ite]
  have hc : (∑ j : Fin m, ∑ i : Fin n,
      q.pair (i.castAdd m) (j.natAdd n)*(bit (u i)*bit (z j)))=
      ∑ i : Fin n, ∑ j : Fin m, q.pair (i.castAdd m) (j.natAdd n)*(bit (u i)*bit (z j)) :=
    Finset.sum_comm
  rw [hc]
  ring

theorem current_ilp_packed_neg (xs ys : List Int) :
    ilpPackedDot xs (ys.map Neg.neg)= -ilpPackedDot xs ys := by
  induction xs generalizing ys with
  | nil => simp [ilpPackedDot]
  | cons a rest ih =>
    cases ys with
    | nil => simp [ilpPackedDot]
    | cons b tail =>
      change a*(-b)+ilpPackedDot rest (tail.map Neg.neg)= -(a*b+ilpPackedDot rest tail)
      rw [ih]
      ring

theorem current_ilp_packed_zero_row (xs : List Int) :
    ilpPackedDot xs (List.replicate xs.length 0)=0 := by
  induction xs with
  | nil => rfl
  | cons a rest ih => simpa [ilpPackedDot,List.replicate_succ] using ih

theorem current_ilp_packed_objective_padding {α : Type} (slots : List α)
    (c f : α → Int) (extra : List Int) :
    ilpPackedDot (slots.map c ++ extra)
      (slots.map f ++ List.replicate extra.length 0)=
      ilpPackedDot (slots.map c) (slots.map f) := by
  induction slots with
  | nil => simpa [ilpPackedDot] using current_ilp_packed_zero_row extra
  | cons a rest ih => simpa [ilpPackedDot] using congrArg (fun v => c a*f a+v) ih

/-- Literal packed default rows, including the builder's negated inequalities. -/
def IlpPackedFixedRows {n m : Nat} (q : Quadratic (n+m)) (codes : Fin m → Nat)
    (f : Assignment n → Bool) : Prop :=
  let coeffs := (ilpPackedSlots n m).map (ilpPackedCoefficient q)
  let row := fun u z => (ilpPackedSlots n m).map (ilpPackedFeature u z)
  ∀ u, (if f u then ilpPackedDot coeffs (row u (ilpFunctionBits codes u))=0
    else ilpPackedDot coeffs ((row u (ilpFunctionBits codes u)).map Neg.neg)≤ -olderSynthesisViolation f u) ∧
    ∀ bad : Assignment m, (∃ j,bad j=true) →
      ilpPackedDot coeffs
        ((row u (fun j => Bool.xor (ilpFunctionBits codes u j) (bad j))).map Neg.neg)≤ -olderSynthesisViolation f u

theorem current_ilp_packed_fixed_rows_iff {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool) :
    IlpPackedFixedRows q codes f ↔ IlpFixedSignedRows q codes f := by
  unfold IlpPackedFixedRows IlpFixedSignedRows
  simp only [current_ilp_packed_neg,current_ilp_packed_row_energy,older_synthesis_feature_dot_eval]

theorem current_ilp_packed_fixed_rows_provider {n m : Nat} (q : Quadratic (n+m))
    (codes : Fin m → Nat) (f : Assignment n → Bool)
    (hr : IlpPackedFixedRows q codes f) :
    IlpFunctionProvider q codes (fun u => f u=true) :=
  current_ilp_fixed_signed_rows_provider q codes f
    ((current_ilp_packed_fixed_rows_iff q codes f).mp hr)

end CryptoQUBO
