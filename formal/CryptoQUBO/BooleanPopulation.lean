module
public import CryptoQUBO.FinitePopulation
@[expose] public section
namespace CryptoQUBO

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))

def disjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)

def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega

theorem population_sum (arity : Nat) (x : Assignment arity) :
    population arity x = (List.ofFn fun i => natBit (x i)).sum := by
  induction arity with
  | zero => simp [population]
  | succ arity ih => simp [population, List.ofFn_succ, ih]

theorem population_mod_two (arity : Nat) (x : Assignment arity) :
    population arity x % 2 = natBit (parity arity x) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : parity arity (fun i => x i.succ) <;>
      simp [population, parity, natBit, hb, hp] at ht ⊢ <;> omega

theorem population_positive_iff (arity : Nat) (x : Assignment arity) :
    0 < population arity x ↔ disjunction arity x = true := by
  induction arity with
  | zero => simp [population, disjunction]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : disjunction arity (fun i => x i.succ) <;>
      simp [population, disjunction, natBit, hb, hp] at ht ⊢ <;> omega

theorem population_full_iff (arity : Nat) (x : Assignment arity) :
    population arity x = arity ↔ conjunction arity x = true := by
  induction arity with
  | zero => simp [population, conjunction]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    have hbound := population_bound arity (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : conjunction arity (fun i => x i.succ) <;>
      simp [population, conjunction, natBit, hb, hp] at ht ⊢ <;> omega

theorem encodes_input {X Y A : Type} {energy : X → A → Int} {relation : X → Prop}
    (he : Encodes energy relation) (f : Y → X) :
    Encodes (fun y a => energy (f y) a) (fun y => relation (f y)) :=
  ⟨fun y a => he.nonnegative (f y) a, fun y => he.zero_iff (f y)⟩

def populationFin (arity : Nat) (x : Assignment arity) : Fin (arity + 1) :=
  ⟨population arity x, by have h := population_bound arity x; omega⟩

def oddBitsEnergy (arity : Nat) (x : Assignment arity)
    (s : Assignment (registerWidth ((arity - 1) / 2))) : Int :=
  oddRegisterEnergy arity (populationFin arity x) s

theorem oddBitsEnergy_correct (arity : Nat) :
    Encodes (oddBitsEnergy arity) (fun x => parity arity x = true) := by
  have he := encodes_input (oddRegisterEnergy_correct arity) (populationFin arity)
  refine ⟨he.nonnegative, ?_⟩
  intro x
  unfold oddBitsEnergy
  rw [he.zero_iff]
  change population arity x % 2 = 1 ↔ parity arity x = true
  rw [population_mod_two]
  cases parity arity x <;> decide

def evenBitsEnergy (arity : Nat) (x : Assignment arity)
    (s : Assignment (registerWidth (arity / 2))) : Int :=
  evenRegisterEnergy arity (populationFin arity x) s

theorem evenBitsEnergy_correct (arity : Nat) :
    Encodes (evenBitsEnergy arity) (fun x => parity arity x = false) := by
  have he := encodes_input (evenRegisterEnergy_correct arity) (populationFin arity)
  refine ⟨he.nonnegative, ?_⟩
  intro x
  unfold evenBitsEnergy
  rw [he.zero_iff]
  change population arity x % 2 = 0 ↔ parity arity x = false
  rw [population_mod_two]
  cases parity arity x <;> decide

def rangeBitsEnergy (arity : Nat) (lower : Int) (span : Nat) (x : Assignment arity)
    (s : Assignment span.log2) : Int :=
  rangeRegisterEnergy lower span span.log2 s (population arity x : Int)

theorem rangeBitsEnergy_correct (arity : Nat) (lower : Int) (span : Nat) :
    Encodes (rangeBitsEnergy arity lower span)
      (fun x => lower ≤ (population arity x : Int) ∧
        (population arity x : Int) ≤ lower + (span : Int)) := by
  exact encodes_input (rangeRegisterEnergy_correct lower span)
    (fun x => (population arity x : Int))

def orBitsEnergy (arity : Nat) (x : Assignment arity)
    (s : Assignment (arity - 1).log2) : Int :=
  rangeBitsEnergy arity 1 (arity - 1) x s

theorem orBitsEnergy_correct (arity : Nat) (ha : 0 < arity) :
    Encodes (orBitsEnergy arity) (fun x => disjunction arity x = true) := by
  have he := rangeBitsEnergy_correct arity 1 (arity - 1)
  refine ⟨he.nonnegative, ?_⟩
  intro x
  unfold orBitsEnergy
  rw [he.zero_iff]
  have hb := population_bound arity x
  rw [← population_positive_iff]
  omega

/-- Eq. (27), retaining the offset arity^2, needs no auxiliaries. -/
theorem conjunction_square_correct (arity : Nat) :
    Encodes (fun x (_ : Assignment 0) => squarePenalty (population arity x : Int) (arity : Int))
      (fun x => conjunction arity x = true) := by
  refine ⟨fun x s => squarePenalty_nonnegative _ _, ?_⟩
  intro x
  constructor
  · rintro ⟨s, hs⟩
    have he := (squarePenalty_zero_iff _ _).mp hs
    exact (population_full_iff arity x).mp (by omega)
  · intro hx
    have he := (population_full_iff arity x).mpr hx
    exact ⟨Fin.elim0, (squarePenalty_zero_iff _ _).mpr (by omega)⟩

/-- Eqs. (25)--(26): an output wire is constrained to the actual input XOR. -/
theorem parity_equivalence_correct (arity : Nat) :
    Encodes (fun (x : Assignment arity × Bool) s =>
      oddBitsEnergy (arity + 1) (Fin.cases (!x.2) x.1) s)
      (fun x => x.2 = parity arity x.1) := by
  have he := encodes_input (oddBitsEnergy_correct (arity + 1))
    (fun x : Assignment arity × Bool => Fin.cases (!x.2) x.1)
  refine ⟨he.nonnegative, ?_⟩
  intro x
  rw [he.zero_iff]
  simp only [parity, Fin.cases_zero, Fin.cases_succ]
  cases x.2 <;> cases parity arity x.1 <;> decide

end CryptoQUBO
