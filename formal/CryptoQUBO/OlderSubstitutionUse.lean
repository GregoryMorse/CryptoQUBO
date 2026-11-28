module
public import CryptoQUBO.OlderSynthesisObjective
public import CryptoQUBO.OlderExampleEncoding
public import CryptoQUBO.OlderTruthIndex
public import CryptoQUBO.OlderSynthesisProductSource
public import Mathlib.Data.Fin.Tuple.Basic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

abbrev OlderSubstitutionTableIndex (n m : Nat) := Assignment n × Fin m
def olderSubstitutionTable {n m : Nat} (g : Fin m → Assignment n → Bool) :
    OlderSubstitutionTableIndex n m → Bool := fun p => g p.2 p.1
def olderSubstitutionFunctions {n m : Nat} (table : OlderSubstitutionTableIndex n m → Bool) :
    Fin m → Assignment n → Bool := fun k x => table (x,k)

theorem older_substitution_table_coordinate {n m : Nat}
    (g : Fin m → Assignment n → Bool) (x : Assignment n) (k : Fin m) :
    olderSubstitutionTable g (x,k) = g k x := rfl

theorem older_substitution_table_functions_inverse {n m : Nat}
    (g : Fin m → Assignment n → Bool) :
    olderSubstitutionFunctions (olderSubstitutionTable g) = g := rfl

theorem older_substitution_functions_table_inverse {n m : Nat}
    (table : OlderSubstitutionTableIndex n m → Bool) :
    olderSubstitutionTable (olderSubstitutionFunctions table) = table := by
  funext p
  rfl

theorem older_substitution_table_variable_count (n m : Nat) :
    Fintype.card (OlderSubstitutionTableIndex n m) = 2 ^ n * m := by
  simp [OlderSubstitutionTableIndex, Assignment]

theorem older_substitution_table_assignment_count (n m : Nat) :
    Fintype.card (OlderSubstitutionTableIndex n m → Bool) = 2 ^ (2 ^ n * m) := by
  rw [Fintype.card_fun, older_substitution_table_variable_count]
  rfl

def olderSubstitutionIncidentCoefficient {t : Nat} (q : Quadratic t) (a i : Fin t) : Int :=
  if i = a then q.linear a else if i < a then q.pair i a else q.pair a i

def olderSubstitutionIncidentL1 {t : Nat} (q : Quadratic t) (a : Fin t) : Int :=
  ∑ i, |olderSubstitutionIncidentCoefficient q a i|

theorem older_substitution_incident_linear {t : Nat} (q : Quadratic t) (a : Fin t) :
    olderSubstitutionIncidentCoefficient q a a = q.linear a := by
  simp [olderSubstitutionIncidentCoefficient]

theorem older_substitution_incident_pair_left {t : Nat} (q : Quadratic t)
    (a i : Fin t) (hi : a < i) :
    olderSubstitutionIncidentCoefficient q a i = q.pair a i := by
  simp [olderSubstitutionIncidentCoefficient, ne_of_gt hi, not_lt_of_ge (le_of_lt hi)]

theorem older_substitution_incident_pair_right {t : Nat} (q : Quadratic t)
    (a i : Fin t) (hi : i < a) :
    olderSubstitutionIncidentCoefficient q a i = q.pair i a := by
  simp [olderSubstitutionIncidentCoefficient, ne_of_lt hi, hi]

theorem older_substitution_incident_zero_components {t : Nat} (q : Quadratic t)
    (a : Fin t) :
    (∀ i, olderSubstitutionIncidentCoefficient q a i = 0) ↔
    q.linear a = 0 ∧ ∀ i j, i < j → (i = a ∨ j = a) → q.pair i j = 0 := by
  constructor
  · intro h
    refine ⟨by simpa [older_substitution_incident_linear] using h a, ?_⟩
    intro i j hij ha
    rcases ha with rfl | rfl
    · simpa [older_substitution_incident_pair_left q i j hij] using h j
    · simpa [older_substitution_incident_pair_right q j i hij] using h i
  · rintro ⟨hl, hp⟩ i
    by_cases he : i = a
    · subst i
      simpa [older_substitution_incident_linear] using hl
    · by_cases hi : i < a
      · rw [older_substitution_incident_pair_right q a i hi]
        exact hp i a hi (Or.inr rfl)
      · have hai : a < i := by omega
        rw [older_substitution_incident_pair_left q a i hai]
        exact hp a i hai (Or.inl rfl)

theorem older_substitution_incident_coefficient_box {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (hq : OlderSynthesisCoefficientBox C q) :
    ∀ i, -C ≤ olderSubstitutionIncidentCoefficient q a i ∧
      olderSubstitutionIncidentCoefficient q a i ≤ C := by
  obtain ⟨hl, hp, _⟩ := (older_synthesis_box_components C q).mp hq
  intro i
  by_cases he : i = a
  · subst i
    simpa [older_substitution_incident_linear] using hl a
  · by_cases hi : i < a
    · rw [older_substitution_incident_pair_right q a i hi]
      exact hp i a hi
    · have hai : a < i := by omega
      rw [older_substitution_incident_pair_left q a i hai]
      exact hp a i hai

theorem older_substitution_incident_group_bound {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (hq : OlderSynthesisCoefficientBox C q) :
    0 ≤ olderSubstitutionIncidentL1 q a ∧ olderSubstitutionIncidentL1 q a ≤ (t : Int) * C := by
  simpa [olderSubstitutionIncidentL1, olderSynthesisL1, mul_comm] using
    older_synthesis_L1_total_bound C (olderSubstitutionIncidentCoefficient q a)
      (older_substitution_incident_coefficient_box C q a hq)

theorem older_substitution_incident_group_zero_iff {t : Nat} (q : Quadratic t) (a : Fin t) :
    olderSubstitutionIncidentL1 q a = 0 ↔
      ∀ i, olderSubstitutionIncidentCoefficient q a i = 0 := by
  unfold olderSubstitutionIncidentL1
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun i _ => abs_nonneg (olderSubstitutionIncidentCoefficient q a i))]
  simp only [Finset.mem_univ, forall_true_left, abs_eq_zero]

def olderSubstitutionUseRow {t : Nat} (C : Int) (q : Quadratic t) (a : Fin t)
    (z : Bool) : Prop := olderSubstitutionIncidentL1 q a ≤ (t : Int) * C * bit z

theorem older_substitution_use_row_false_iff {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) :
    olderSubstitutionUseRow C q a false ↔
      ∀ i, olderSubstitutionIncidentCoefficient q a i = 0 := by
  have hn : 0 ≤ olderSubstitutionIncidentL1 q a := Finset.sum_nonneg (fun _ _ => abs_nonneg _)
  simp only [olderSubstitutionUseRow, bit, Bool.false_eq_true, ↓reduceIte, mul_zero]
  rw [← older_substitution_incident_group_zero_iff]
  omega

theorem older_substitution_use_row_true {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (hq : OlderSynthesisCoefficientBox C q) :
    olderSubstitutionUseRow C q a true := by
  simpa [olderSubstitutionUseRow, bit] using (older_substitution_incident_group_bound C q a hq).2

theorem older_substitution_zero_incident_energy_invariant {t : Nat} (q : Quadratic t)
    (a : Fin t) (hz : ∀ i, olderSubstitutionIncidentCoefficient q a i = 0)
    (x x' : Assignment t) (he : ∀ i, i ≠ a → x i = x' i) : q.eval x = q.eval x' := by
  obtain ⟨hl, hp⟩ := (older_substitution_incident_zero_components q a).mp hz
  have hlinear : ∀ i, q.linear i * bit (x i) = q.linear i * bit (x' i) := by
    intro i
    by_cases hi : i = a
    · subst i
      simp [hl]
    · rw [he i hi]
  have hpair : ∀ i j,
      (if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0) =
      (if i.val < j.val then q.pair i j * bit (x' i) * bit (x' j) else 0) := by
    intro i j
    by_cases hij : i.val < j.val
    · by_cases ha : i = a ∨ j = a
      · simp [hij, hp i j hij ha]
      · have hi : i ≠ a := fun h => ha (Or.inl h)
        have hj : j ≠ a := fun h => ha (Or.inr h)
        simp only [hij, ↓reduceIte, he i hi, he j hj]
    · simp [hij]
  simp only [Quadratic.eval, hlinear, hpair]

theorem older_substitution_zero_use_energy_invariant {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (hrow : olderSubstitutionUseRow C q a false)
    (x x' : Assignment t) (he : ∀ i, i ≠ a → x i = x' i) : q.eval x = q.eval x' := by
  exact older_substitution_zero_incident_energy_invariant q a
    ((older_substitution_use_row_false_iff C q a).mp hrow) x x' he

theorem older_substitution_use_flag_minimum {t : Nat} (C W : Int) (hW : 0 < W)
    (q : Quadratic t) (a : Fin t) (hq : OlderSynthesisCoefficientBox C q) (z : Bool) :
    (olderSubstitutionUseRow C q a z ∧ ∀ z', olderSubstitutionUseRow C q a z' →
      W * bit z ≤ W * bit z') ↔
      (z = false ↔ ∀ i, olderSubstitutionIncidentCoefficient q a i = 0) := by
  have ht := older_substitution_use_row_true C q a hq
  have hf := older_substitution_use_row_false_iff C q a
  cases z with
  | false =>
    simp only [true_iff] at *
    constructor
    · exact fun h => hf.mp h.1
    · intro hz
      refine ⟨hf.mpr hz, ?_⟩
      intro z' _
      cases z' with
      | false => simp [bit]
      | true => simpa [bit] using (le_of_lt hW)
  | true =>
    simp only [Bool.true_eq_false, false_iff]
    constructor
    · intro h hz
      have hb := h.2 false (hf.mpr hz)
      simp [bit] at hb
      omega
    · intro hz
      refine ⟨ht, ?_⟩
      intro z' hr
      cases z' with
      | false => exact False.elim (hz (hf.mp hr))
      | true => exact le_refl _

theorem older_substitution_example_150_index :
    olderTruthIndex (fun a b c => Bool.xor (Bool.xor a b) c) = 150 := by decide

theorem older_substitution_example_absolute_variables :
    ∀ i : Fin 10, olderExampleVector ⟨11 + i.val, by omega⟩ =
      |olderExampleVector ⟨i.val, by omega⟩| := by decide

theorem older_substitution_example_support_variables :
    ∀ i : Fin 10, olderExampleVector ⟨21 + i.val, by omega⟩ =
      olderSynthesisSupportBit (olderExampleVector ⟨i.val, by omega⟩) := by decide

theorem older_substitution_example_auxiliary_group :
    olderExampleVector 17 + olderExampleVector 18 + olderExampleVector 19 + olderExampleVector 20 = 12 ∧
    olderExampleVector 31 = 1 ∧
    olderExampleVector 17 + olderExampleVector 18 + olderExampleVector 19 + olderExampleVector 20 ≤
      (3 + 1) * 12 * olderExampleVector 31 := by decide

theorem older_substitution_example_nonzero_use_and_encoding :
    (∀ x, olderIntegerProgramFeasible olderExampleProgram x → 1 ≤ x 31) ∧
    (∀ x, olderIntegerProgramFeasible olderExampleProgram x → ∀ a b c,
      (∃ s, olderExampleVariableEnergy x a b c s = 0) ↔ Bool.xor (Bool.xor a b) c = true) :=
  ⟨older_example_auxiliary_flag_minimum, older_example_feasible_parity_zero_witness⟩

theorem older_substitution_incident_epigraph_bound {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (y : Fin t → Int)
    (hy : ∀ i, |olderSubstitutionIncidentCoefficient q a i| ≤ y i ∧ y i ≤ C) :
    olderSubstitutionIncidentL1 q a ≤ ∑ i, y i ∧ (∑ i, y i) ≤ (t : Int) * C := by
  refine ⟨Finset.sum_le_sum (fun i _ => (hy i).1), ?_⟩
  simpa using (Finset.sum_le_sum (s := Finset.univ) (fun i _ => (hy i).2))

theorem older_substitution_zero_epigraph_use_implies_unused {t : Nat} (C : Int)
    (q : Quadratic t) (a : Fin t) (y : Fin t → Int)
    (hy : ∀ i, |olderSubstitutionIncidentCoefficient q a i| ≤ y i)
    (hrow : (∑ i, y i) ≤ (t : Int) * C * bit false) :
    ∀ i, olderSubstitutionIncidentCoefficient q a i = 0 := by
  have hl : olderSubstitutionIncidentL1 q a ≤ ∑ i, y i :=
    Finset.sum_le_sum (fun i _ => hy i)
  have hn : 0 ≤ olderSubstitutionIncidentL1 q a := Finset.sum_nonneg (fun _ _ => abs_nonneg _)
  have he : olderSubstitutionIncidentL1 q a = 0 := by simp [bit] at hrow; omega
  exact (older_substitution_incident_group_zero_iff q a).mp he

def olderSubstitutionEliminate {n : Nat} (q : Quadratic (n + 1)) (a : Fin (n + 1)) :
    Quadratic n where
  constant := q.constant
  linear := fun i => q.linear (a.succAbove i)
  pair := fun i j => q.pair (a.succAbove i) (a.succAbove j)

theorem older_substitution_eliminate_energy {n : Nat} (q : Quadratic (n + 1))
    (a : Fin (n + 1)) (hz : ∀ i, olderSubstitutionIncidentCoefficient q a i = 0)
    (x : Assignment n) (b : Bool) :
    (olderSubstitutionEliminate q a).eval x = q.eval (a.insertNth b x) := by
  obtain ⟨hl, hp⟩ := (older_substitution_incident_zero_components q a).mp hz
  let u : Assignment (n + 1) := a.insertNth b x
  let F : Fin (n + 1) → Fin (n + 1) → Int := fun i j =>
    if i.val < j.val then q.pair i j * bit (u i) * bit (u j) else 0
  have hleft : ∀ j, F a j = 0 := by
    intro j
    dsimp [F]
    split
    · rename_i hij
      simp [hp a j hij (Or.inl rfl)]
    · rfl
  have hright : ∀ i, F i a = 0 := by
    intro i
    dsimp [F]
    split
    · rename_i hij
      simp [hp i a hij (Or.inr rfl)]
    · rfl
  have hin : ∀ i : Fin n, (∑ j, F (a.succAbove i) j) =
      ∑ j : Fin n, F (a.succAbove i) (a.succAbove j) := by
    intro i
    rw [Fin.sum_univ_succAbove (fun j => F (a.succAbove i) j) a]
    simp [hright]
  have hpair : (∑ i, ∑ j, F i j) = ∑ i : Fin n, ∑ j : Fin n,
      F (a.succAbove i) (a.succAbove j) := by
    rw [Fin.sum_univ_succAbove (fun i => ∑ j, F i j) a]
    simp only [hleft, Finset.sum_const_zero, zero_add, hin]
  have hlin : (∑ i, q.linear i * bit (u i)) =
      ∑ i : Fin n, q.linear (a.succAbove i) * bit (x i) := by
    rw [Fin.sum_univ_succAbove (fun i => q.linear i * bit (u i)) a]
    simp [u, hl, Fin.insertNth_apply_succAbove]
  simp only [Quadratic.eval, List.sum_ofFn]
  change q.constant + (∑ i : Fin n, q.linear (a.succAbove i) * bit (x i)) +
      (∑ i : Fin n, ∑ j : Fin n,
        if i.val < j.val then q.pair (a.succAbove i) (a.succAbove j) * bit (x i) * bit (x j) else 0) =
    q.constant + (∑ i, q.linear i * bit (u i)) + (∑ i, ∑ j, F i j)
  rw [hlin, hpair]
  simp only [F, u, Fin.insertNth_apply_succAbove, ← Fin.lt_def,
    Fin.succAbove_lt_succAbove_iff]

theorem older_substitution_eliminate_projection {n : Nat} (q : Quadratic (n + 1))
    (a : Fin (n + 1)) (hz : ∀ i, olderSubstitutionIncidentCoefficient q a i = 0)
    (x : Assignment (n + 1)) :
    (olderSubstitutionEliminate q a).eval (a.removeNth x) = q.eval x := by
  rw [older_substitution_eliminate_energy q a hz (a.removeNth x) (x a),
    Fin.insertNth_self_removeNth]

theorem older_substitution_eliminate_nonnegative_iff {n : Nat} (q : Quadratic (n + 1))
    (a : Fin (n + 1)) (hz : ∀ i, olderSubstitutionIncidentCoefficient q a i = 0) :
    (∀ x, 0 ≤ (olderSubstitutionEliminate q a).eval x) ↔ ∀ x, 0 ≤ q.eval x := by
  constructor
  · intro h x
    rw [← older_substitution_eliminate_projection q a hz x]
    exact h _
  · intro h x
    rw [older_substitution_eliminate_energy q a hz x false]
    exact h _

theorem older_substitution_eliminate_zero_witness_iff {n : Nat} (q : Quadratic (n + 1))
    (a : Fin (n + 1)) (hz : ∀ i, olderSubstitutionIncidentCoefficient q a i = 0) :
    (∃ x, (olderSubstitutionEliminate q a).eval x = 0) ↔ ∃ x, q.eval x = 0 := by
  constructor
  · rintro ⟨x,hx⟩
    exact ⟨a.insertNth false x, (older_substitution_eliminate_energy q a hz x false).symm.trans hx⟩
  · rintro ⟨x,hx⟩
    exact ⟨a.removeNth x, (older_substitution_eliminate_projection q a hz x).trans hx⟩

theorem older_substitution_auxiliary_incident_label_count (n m : Nat) (_a : Fin (n + m)) :
    Fintype.card (Fin (n + m)) = n + m := Fintype.card_fin (n + m)

def olderSubstitutionExampleQubo : Quadratic 4 where
  constant := 1
  linear := fun i => if i.val = 0 then 3 else if i.val = 1 then 3 else if i.val = 2 then -1 else 0
  pair := fun i j =>
    if i.val = 0 ∧ j.val = 1 then 2
    else if i.val = 0 ∧ j.val = 2 then -2
    else if i.val = 1 ∧ j.val = 2 then -2
    else if i.val = 0 ∧ j.val = 3 then -4
    else if i.val = 1 ∧ j.val = 3 then -4
    else if i.val = 2 ∧ j.val = 3 then 4 else 0

theorem older_substitution_example_quadratic_energy (a b c s : Bool) :
    olderSubstitutionExampleQubo.eval
      (fun i => if i.val = 0 then a else if i.val = 1 then b else if i.val = 2 then c else s) =
      olderExampleEnergy a b c s := by
  have h : ∀ a b c s : Bool, olderSubstitutionExampleQubo.eval
      (fun i => if i.val = 0 then a else if i.val = 1 then b else if i.val = 2 then c else s) =
      olderExampleEnergy a b c s := by decide
  exact h a b c s

theorem older_substitution_example_incident_labels :
    ∀ i : Fin 4, |olderSubstitutionIncidentCoefficient olderSubstitutionExampleQubo 3 i| =
      olderExampleVector ⟨17 + i.val, by omega⟩ := by decide

theorem older_substitution_example_corrected_use_row :
    OlderSynthesisCoefficientBox 12 olderSubstitutionExampleQubo ∧
    olderSubstitutionIncidentL1 olderSubstitutionExampleQubo 3 = 12 ∧
    olderSubstitutionUseRow 12 olderSubstitutionExampleQubo 3 true ∧
    ¬ olderSubstitutionUseRow 12 olderSubstitutionExampleQubo 3 false := by
  constructor
  · rw [older_synthesis_box_components]
    decide
  · refine ⟨by decide, ?_, ?_⟩
    · unfold olderSubstitutionUseRow
      decide
    · unfold olderSubstitutionUseRow
      decide

end CryptoQUBO
