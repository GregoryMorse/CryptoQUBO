module
public import CryptoQUBO.Population
public import CryptoQUBO.Registers
@[expose] public section

namespace CryptoQUBO

/-- Finite Boolean version of Eqs. (13)--(15), with the zero-bit case explicit. -/
def oddRegisterEnergy (arity : Nat) (p : Fin (arity + 1))
    (x : Assignment (registerWidth ((arity - 1) / 2))) : Int :=
  squarePenalty (p.val : Int) (1 + 2 * (boundedValue ((arity - 1) / 2) x : Int))

theorem oddRegisterEnergy_correct (arity : Nat) :
    Encodes (oddRegisterEnergy arity) (fun p => p.val % 2 = 1) := by
  refine ⟨fun p x => squarePenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨x, hx⟩
    have he := (squarePenalty_zero_iff _ _).mp hx
    omega
  · intro hp
    have hbound := p.isLt
    have ht : (p.val - 1) / 2 ≤ (arity - 1) / 2 := by omega
    obtain ⟨x, hx⟩ := boundedValue_covers _ _ ht
    refine ⟨x, (squarePenalty_zero_iff _ _).mpr ?_⟩
    rw [hx]
    omega

def evenRegisterEnergy (arity : Nat) (p : Fin (arity + 1))
    (x : Assignment (registerWidth (arity / 2))) : Int :=
  squarePenalty (p.val : Int) (2 * (boundedValue (arity / 2) x : Int))

theorem evenRegisterEnergy_correct (arity : Nat) :
    Encodes (evenRegisterEnergy arity) (fun p => p.val % 2 = 0) := by
  refine ⟨fun p x => squarePenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨x, hx⟩
    have he := (squarePenalty_zero_iff _ _).mp hx
    omega
  · intro hp
    have hbound := p.isLt
    have ht : p.val / 2 ≤ arity / 2 := by omega
    obtain ⟨x, hx⟩ := boundedValue_covers _ _ ht
    refine ⟨x, (squarePenalty_zero_iff _ _).mpr ?_⟩
    rw [hx]
    omega

/-- Corrected Eq. (23): the maximum lower root is H-1 rather than H.
    `span = H-L`. One distinguished bit and `width` low bits are used. -/
def rangeBase (width span : Nat) (x : Bool × Assignment width) : Nat :=
  2 * binaryValue width x.2 + (span + 1 - 2 ^ (width + 1)) * natBit x.1

theorem rangeBase_bound (width span : Nat) (hlo : 2 ^ (width + 1) ≤ span + 1)
    (x : Bool × Assignment width) : rangeBase width span x + 1 ≤ span := by
  have hb := binaryValue_bound width x.2
  simp only [Nat.pow_succ] at hlo
  cases hx : x.1 <;> simp [rangeBase, natBit, hx, Nat.pow_succ] <;> omega

theorem rangeBase_covers (width span value : Nat)
    (hlo : 2 ^ (width + 1) ≤ span + 1)
    (hhi : span + 1 ≤ 2 ^ (width + 2)) (hv : value ≤ span) :
    ∃ x : Bool × Assignment width,
      value = rangeBase width span x ∨ value = rangeBase width span x + 1 := by
  by_cases hl : value < 2 ^ (width + 1)
  · have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hl
      omega
    obtain ⟨tail, ht⟩ := binaryValue_covers width (value / 2) hq
    refine ⟨(false, tail), ?_⟩
    simp [rangeBase, natBit, ht]
    omega
  · have hc : span + 1 - 2 ^ (width + 1) ≤ value := by
      simp only [Nat.pow_succ] at hhi
      omega
    have hu : value - (span + 1 - 2 ^ (width + 1)) < 2 ^ (width + 1) := by omega
    have hq : (value - (span + 1 - 2 ^ (width + 1))) / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hu
      omega
    obtain ⟨tail, ht⟩ := binaryValue_covers width _ hq
    refine ⟨(true, tail), ?_⟩
    simp [rangeBase, natBit, ht]
    omega

theorem rangeBoolean_encoding (width span : Nat) (lower : Int)
    (hlo : 2 ^ (width + 1) ≤ span + 1)
    (hhi : span + 1 ≤ 2 ^ (width + 2)) :
    Encodes (fun p x => adjacentPenalty p (lower + (rangeBase width span x : Int)))
      (fun p => lower ≤ p ∧ p ≤ lower + (span : Int)) := by
  refine ⟨fun p x => adjacentPenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨x, hx⟩
    have he := (adjacentPenalty_zero_iff _ _).mp hx
    have hb := rangeBase_bound width span hlo x
    omega
  · rintro ⟨hl, hu⟩
    have hv : (p - lower).toNat ≤ span := by omega
    obtain ⟨x, hx⟩ := rangeBase_covers width span _ hlo hhi hv
    refine ⟨x, (adjacentPenalty_zero_iff _ _).mpr ?_⟩
    omega

/-- Reindexing auxiliaries is valid only with a surjective reconstruction. -/
theorem encodes_reindex {X A B : Type} {energy : X → A → Int} {relation : X → Prop}
    (he : Encodes energy relation) (f : B → A) (hf : ∀ a, ∃ b, f b = a) :
    Encodes (fun x b => energy x (f b)) relation := by
  refine ⟨fun x b => he.nonnegative x (f b), ?_⟩
  intro x
  constructor
  · rintro ⟨b, hb⟩
    exact (he.zero_iff x).mp ⟨f b, hb⟩
  · intro hx
    obtain ⟨a, ha⟩ := (he.zero_iff x).mpr hx
    obtain ⟨b, hb⟩ := hf a
    exact ⟨b, by simpa [hb] using ha⟩

def splitRegister (width : Nat) (x : Assignment (width + 1)) : Bool × Assignment width :=
  (x 0, fun i => x i.succ)

theorem splitRegister_surjective (width : Nat) :
    ∀ x, ∃ y, splitRegister width y = x := by
  rintro ⟨top, tail⟩
  exact ⟨Fin.cases top tail, by simp [splitRegister]⟩

theorem range_zero_bit_singleton (lower : Int) :
    Encodes (fun p (_ : Assignment 0) => squarePenalty p lower)
      (fun p => lower ≤ p ∧ p ≤ lower) := by
  refine ⟨fun p x => squarePenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨x, hx⟩
    have he := (squarePenalty_zero_iff _ _).mp hx
    omega
  · intro hp
    exact ⟨Fin.elim0, (squarePenalty_zero_iff _ _).mpr (by omega)⟩

theorem range_zero_bit_pair (lower : Int) :
    Encodes (fun p (_ : Assignment 0) => adjacentPenalty p lower)
      (fun p => lower ≤ p ∧ p ≤ lower + 1) := by
  refine ⟨fun p x => adjacentPenalty_nonnegative _ _, ?_⟩
  intro p
  constructor
  · rintro ⟨x, hx⟩
    have he := (adjacentPenalty_zero_iff _ _).mp hx
    omega
  · intro hp
    exact ⟨Fin.elim0, (adjacentPenalty_zero_iff _ _).mpr (by omega)⟩

/-- `width` is explicit so the zero-bit cases cannot use a nonexistent highest bit. -/
def rangeRegisterEnergy (lower : Int) (span : Nat) :
    (width : Nat) → Assignment width → Int → Int
  | 0, _, p => if span = 0 then squarePenalty p lower else adjacentPenalty p lower
  | width + 1, x, p => adjacentPenalty p
      (lower + (rangeBase width span (splitRegister width x) : Int))

/-- Constructive Range Encoding Theorem, including both endpoints and singleton
    intervals, on exactly floor(log2(H-L)) Boolean auxiliaries. -/
theorem rangeRegisterEnergy_correct (lower : Int) (span : Nat) :
    Encodes (fun p x => rangeRegisterEnergy lower span span.log2 x p)
      (fun p => lower ≤ p ∧ p ≤ lower + (span : Int)) := by
  by_cases hs : span = 0
  · subst span
    simpa [rangeRegisterEnergy, Nat.log2_def] using range_zero_bit_singleton lower
  · obtain ⟨hl, hu⟩ := log2_power_bracket span (by omega)
    cases hw : span.log2 with
    | zero =>
      have hspan : span = 1 := by rw [hw] at hu; simp at hu; omega
      subst span
      simpa [rangeRegisterEnergy, Nat.log2_def] using range_zero_bit_pair lower
    | succ width =>
      rw [hw] at hl hu
      have he := rangeBoolean_encoding width span lower
        (by simp only [Nat.pow_succ] at hl; omega)
        (by simp only [Nat.pow_succ] at hu ⊢; omega)
      have hr := encodes_reindex he (splitRegister width) (splitRegister_surjective width)
      simpa [hw, rangeRegisterEnergy] using hr

end CryptoQUBO
