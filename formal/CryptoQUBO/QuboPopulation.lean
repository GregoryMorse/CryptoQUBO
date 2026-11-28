module
public import CryptoQUBO.AffineProduct
public import CryptoQUBO.BooleanPopulation
@[expose] public section
namespace CryptoQUBO

theorem affineEval_nil (n : Nat) (x : Assignment n) : affineEval ([] : Affine n) x = 0 := rfl

theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl

def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

theorem populationAffine_correct {total : Nat} (arity : Nat) (embed : Fin arity → Fin total)
    (x : Assignment total) :
    affineEval (populationAffine arity embed) x =
      (population arity (fun i => x (embed i)) : Int) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    simp only [populationAffine, affineEval_cons, linearTermEval, Int.one_mul]
    change bit (x (embed 0)) + affineEval (populationAffine arity (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + (population arity (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

theorem binaryAffine_correct {total : Nat} (width : Nat) (embed : Fin width → Fin total)
    (x : Assignment total) :
    affineEval (binaryAffine width embed) x =
      (binaryValue width (fun i => x (embed i)) : Int) := by
  induction width with
  | zero => rfl
  | succ width ih =>
    simp only [binaryAffine, affineEval_cons, linearTermEval, Int.one_mul, affineScale_eval]
    change bit (x (embed 0)) + 2 * affineEval (binaryAffine width (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + 2 * (binaryValue width (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]

def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, by simp [registerWidth]⟩) ++
    [.linear ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, by simp [registerWidth]⟩)]

theorem boundedAffine_correct {total : Nat} (cap : Nat)
    (embed : Fin (registerWidth cap) → Fin total) (x : Assignment total) :
    affineEval (boundedAffine cap embed) x =
      (boundedValue cap (fun i => x (embed i)) : Int) := by
  cases cap with
  | zero => rfl
  | succ cap =>
    simp only [boundedAffine, affineEval_append, binaryAffine_correct, affineEval_cons,
      affineEval_nil, linearTermEval, Int.add_zero]
    change (binaryValue (cap + 1).log2 (fun i =>
      x (embed ⟨i.val + 1, by simp [registerWidth]⟩)) : Int) +
      ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int) *
        bit (x (embed ⟨0, by simp [registerWidth]⟩)) =
      (binaryValue (cap + 1).log2 (fun i =>
      x (embed ⟨i.val + 1, by simp [registerWidth]⟩)) : Int) +
      ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int) *
        (natBit (x (embed ⟨0, by simp [registerWidth]⟩)) : Int)
    rw [natBit_cast]

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) :
    Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]

theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]

/-- A single coefficient construction covers both odd and even parity targets. -/
def parityBitsQubo (arity cap : Nat) (offset : Int) :
    Quadratic (arity + registerWidth cap) :=
  let p := populationAffine arity (inputIndex arity (registerWidth cap))
  let t := [LTerm.constant offset] ++
    affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap)))
  let d := affineDifference p t
  affineProductQubo d d

theorem parityBitsQubo_correct (arity cap : Nat) (offset : Int)
    (z : Assignment (arity + registerWidth cap)) :
    (parityBitsQubo arity cap offset).eval z =
      squarePenalty (population arity (fun i => z (inputIndex arity (registerWidth cap) i)) : Int)
        (offset + 2 * (boundedValue cap (fun i => z (auxIndex arity (registerWidth cap) i)) : Int)) := by
  simp only [parityBitsQubo, affineProductQubo_correct, affineDifference_eval,
    affineEval_append, affineEval_cons, affineEval_nil, linearTermEval, Int.add_zero,
    affineScale_eval, populationAffine_correct, boundedAffine_correct]
  simp [squarePenalty, Int.pow_succ]

theorem oddBitsQubo_join (arity : Nat) (x : Assignment arity)
    (s : Assignment (registerWidth ((arity - 1) / 2))) :
    (parityBitsQubo arity ((arity - 1) / 2) 1).eval (joinAssignment x s) =
      oddBitsEnergy arity x s := by
  simp [parityBitsQubo_correct, joinAssignment_input, joinAssignment_aux,
    oddBitsEnergy, oddRegisterEnergy, populationFin]

theorem evenBitsQubo_join (arity : Nat) (x : Assignment arity)
    (s : Assignment (registerWidth (arity / 2))) :
    (parityBitsQubo arity (arity / 2) 0).eval (joinAssignment x s) =
      evenBitsEnergy arity x s := by
  simp [parityBitsQubo_correct, joinAssignment_input, joinAssignment_aux,
    evenBitsEnergy, evenRegisterEnergy, populationFin]

def rangeTargetAffine {total : Nat} (lower : Int) (span : Nat) :
    (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => [.constant lower]
  | width + 1, embed => [.constant lower] ++
    affineScale 2 (binaryAffine width (fun i => embed i.succ)) ++
    [.linear ((span + 1 - 2 ^ (width + 1) : Nat) : Int) (embed 0)]

def rangeTargetValue (lower : Int) (span : Nat) : (width : Nat) → Assignment width → Int
  | 0, _ => lower
  | width + 1, s => lower + (rangeBase width span (splitRegister width s) : Int)

theorem rangeTargetAffine_correct {total : Nat} (lower : Int) (span width : Nat)
    (embed : Fin width → Fin total) (z : Assignment total) :
    affineEval (rangeTargetAffine lower span width embed) z =
      rangeTargetValue lower span width (fun i => z (embed i)) := by
  cases width with
  | zero => simp [rangeTargetAffine, rangeTargetValue, affineEval, linearTermEval]
  | succ width =>
    simp only [rangeTargetAffine, affineEval_append, affineEval_cons, affineEval_nil,
      linearTermEval, Int.add_zero, affineScale_eval, binaryAffine_correct]
    change lower + 2 * (binaryValue width (fun i => z (embed i.succ)) : Int) +
      ((span + 1 - 2 ^ (width + 1) : Nat) : Int) * bit (z (embed 0)) =
      lower + (2 * (binaryValue width (fun i => z (embed i.succ)) : Int) +
      ((span + 1 - 2 ^ (width + 1) : Nat) : Int) * (natBit (z (embed 0)) : Int))
    rw [natBit_cast]
    omega

def rangeQuboWithWidth (arity : Nat) (lower : Int) (span width : Nat) :
    Quadratic (arity + width) :=
  let d := affineDifference
    (populationAffine arity (inputIndex arity width))
    (rangeTargetAffine lower span width (auxIndex arity width))
  if width = 0 ∧ span = 0 then affineProductQubo d d
  else affineProductQubo d (d ++ [.constant (-1)])

theorem rangeQuboWithWidth_correct (arity : Nat) (lower : Int) (span width : Nat)
    (z : Assignment (arity + width)) :
    (rangeQuboWithWidth arity lower span width).eval z =
      rangeRegisterEnergy lower span width (fun i => z (auxIndex arity width i))
        (population arity (fun i => z (inputIndex arity width i)) : Int) := by
  cases width with
  | zero =>
    by_cases hs : span = 0 <;>
      simp [rangeQuboWithWidth, hs, affineProductQubo_correct, affineDifference_eval,
        populationAffine_correct, rangeTargetAffine_correct, rangeTargetValue,
        affineEval_append, affineEval_cons, affineEval_nil, linearTermEval, rangeRegisterEnergy, squarePenalty,
        adjacentPenalty, Int.pow_succ, Int.sub_eq_add_neg]
  | succ width =>
    simp [rangeQuboWithWidth, affineProductQubo_correct, affineDifference_eval,
      populationAffine_correct, rangeTargetAffine_correct, rangeTargetValue,
      affineEval_append, affineEval_cons, affineEval_nil, linearTermEval, rangeRegisterEnergy, adjacentPenalty, Int.sub_eq_add_neg]

def rangeBitsQubo (arity : Nat) (lower : Int) (span : Nat) :
    Quadratic (arity + span.log2) := rangeQuboWithWidth arity lower span span.log2

theorem rangeBitsQubo_join (arity : Nat) (lower : Int) (span : Nat) (x : Assignment arity)
    (s : Assignment span.log2) :
    (rangeBitsQubo arity lower span).eval (joinAssignment x s) =
      rangeBitsEnergy arity lower span x s := by
  simp [rangeBitsQubo, rangeQuboWithWidth_correct, joinAssignment_input,
    joinAssignment_aux, rangeBitsEnergy]

/-- The actual named Range Encoding Theorem: an explicit integer QUBO on exactly
    N + ceil(log2(H-L+1))-1 Booleans. Literal overflow examples remain separate. -/
theorem rangeEncodingTheorem (arity lower upper : Nat) (hlu : lower < upper)
    (_hN : upper ≤ arity) :
    ∃ q : Quadratic (arity + (ceilLog2 (upper - lower + 1) - 1)),
      Encodes (fun x s => q.eval (joinAssignment x s))
        (fun x : Assignment arity =>
          lower ≤ population arity x ∧ population arity x ≤ upper) := by
  have hs : 0 < upper - lower := by omega
  have hm := floor_ceil_range_count (upper - lower) hs
  rw [hm]
  refine ⟨rangeBitsQubo arity (lower : Int) (upper - lower), ?_⟩
  have he := rangeBitsEnergy_correct arity (lower : Int) (upper - lower)
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ (rangeBitsQubo arity (lower : Int) (upper - lower)).eval (joinAssignment x s)
    rw [rangeBitsQubo_join]
    exact he.nonnegative x s
  · intro x
    simp only [rangeBitsQubo_join]
    rw [he.zero_iff]
    omega

/-- Pointwise energy equality transports the complete encoding contract. -/
theorem encodes_energy_congr {X A : Type} {energy energy' : X → A → Int}
    {relation : X → Prop} (he : Encodes energy relation)
    (h : ∀ x a, energy' x a = energy x a) : Encodes energy' relation := by
  refine ⟨?_, ?_⟩
  · intro x a
    change 0 ≤ energy' x a
    rw [h]
    exact he.nonnegative x a
  · intro x
    simp only [h]
    exact he.zero_iff x

theorem oddBitsQubo_correct (arity : Nat) :
    Encodes (fun x s =>
      (parityBitsQubo arity ((arity - 1) / 2) 1).eval (joinAssignment x s))
      (fun x => parity arity x = true) := by
  exact encodes_energy_congr (oddBitsEnergy_correct arity) (oddBitsQubo_join arity)

theorem evenBitsQubo_correct (arity : Nat) :
    Encodes (fun x s =>
      (parityBitsQubo arity (arity / 2) 0).eval (joinAssignment x s))
      (fun x => parity arity x = false) := by
  exact encodes_energy_congr (evenBitsEnergy_correct arity) (evenBitsQubo_join arity)

theorem rangeBitsQubo_correct (arity : Nat) (lower : Int) (span : Nat) :
    Encodes (fun x s => (rangeBitsQubo arity lower span).eval (joinAssignment x s))
      (fun x => lower ≤ (population arity x : Int) ∧
        (population arity x : Int) ≤ lower + (span : Int)) := by
  exact encodes_energy_congr (rangeBitsEnergy_correct arity lower span)
    (rangeBitsQubo_join arity lower span)

theorem conjunctionQubo_join (arity : Nat) (x : Assignment arity) (s : Assignment 0) :
    (parityBitsQubo arity 0 (arity : Int)).eval (joinAssignment x s) =
      squarePenalty (population arity x : Int) (arity : Int) := by
  have hq := parityBitsQubo_correct arity 0 (arity : Int) (joinAssignment x s)
  rw [hq]
  have hx : (fun i => joinAssignment x s (inputIndex arity (registerWidth 0) i)) = x := by
    funext i
    change joinAssignment x s (inputIndex arity 0 i) = x i
    exact joinAssignment_input x s i
  rw [hx]
  simp [boundedValue]

/-- Eq. (27) as an actual coefficient array, with exactly the original input bits. -/
theorem conjunctionQubo_correct (arity : Nat) :
    Encodes (fun (x : Assignment arity) (s : Assignment 0) =>
      (parityBitsQubo arity 0 (arity : Int)).eval (joinAssignment x s))
      (fun x => conjunction arity x = true) := by
  exact encodes_energy_congr (conjunction_square_correct arity) (conjunctionQubo_join arity)

theorem conjunctionQubo_literal (arity : Nat) (x : Assignment arity) (s : Assignment 0) :
    (parityBitsQubo arity 0 (arity : Int)).eval (joinAssignment x s) =
      squarePenalty (arity : Int) (population arity x : Int) := by
  rw [conjunctionQubo_join, squarePenalty_symmetric]

theorem conjunctionPublishedEnergy_correct (arity : Nat) :
    Encodes (fun x (_ : Assignment 0) =>
      squarePenalty (arity : Int) (population arity x : Int))
      (fun x => conjunction arity x = true) := by
  exact encodes_energy_congr (conjunction_square_correct arity)
    (fun x s => squarePenalty_symmetric (arity : Int) (population arity x : Int))

end CryptoQUBO
