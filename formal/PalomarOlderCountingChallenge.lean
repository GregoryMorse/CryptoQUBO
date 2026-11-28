module
public import Mathlib.Data.Nat.Size
public import Mathlib.Data.Finset.Filter
public import Mathlib.Data.Finset.Lattice.Basic
public import Mathlib.Data.Finset.Range
public import Mathlib.Tactic.NormNum

/-! The older paper uses the Boolean population to define its count sets.
The finite examples contrast the cited recursive allocation with the paper’s
separate-clause construction. The binary count sets use bounded bit tests.
The counts here follow the stated constructions. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

def natBit (b : Bool) : Nat := if b then 1 else 0

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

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

def olderIsCount {n : Nat} (X : Finset Nat) (x : Assignment n) : Bool :=
  decide (population n x ∈ X)

theorem older_iscount_iff {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount X x = true ↔ population n x ∈ X := by
  simp [olderIsCount]

theorem older_iscount_sum_iff {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount X x = true ↔
      @List.sum Nat instAddNat (Zero.ofOfNat0 : Zero Nat)
        (List.ofFn fun i => natBit (x i)) ∈ X := by
  change olderIsCount X x = true ↔ (List.ofFn fun i => natBit (x i)).sum ∈ X
  rw [older_iscount_iff, population_sum]

theorem older_printed_count_range (n : Nat) (x : Assignment (n+1)) :
    population (n+1) x ∈ Finset.range (n+2) := by
  simp only [Finset.mem_range]
  have h := population_bound (n+1) x
  omega

theorem older_iscount_restrict {n : Nat} (X : Finset Nat) (x : Assignment n) :
    olderIsCount (X ∩ Finset.range (n+1)) x = olderIsCount X x := by
  have h : population n x ∈ Finset.range (n+1) := by
    simp only [Finset.mem_range]
    have hb := population_bound n x
    omega
  simp [olderIsCount,h]

def olderPriorBinaryCountSet (cap j : Nat) : Finset Nat :=
  (Finset.range (cap+1)).filter (fun c => Nat.testBit c j = true)

theorem older_prior_binary_count_set_mem (cap j c : Nat) :
    c ∈ olderPriorBinaryCountSet cap j ↔ c ≤ cap ∧ Nat.testBit c j = true := by
  simp only [olderPriorBinaryCountSet,Finset.mem_filter,Finset.mem_range,Nat.lt_succ_iff]

theorem older_prior_binary_sets_are_not_single_intervals :
    (3 ∈ olderPriorBinaryCountSet 4 0 ∧ ¬(2^0 ≤ (3:Nat) ∧ 3 ≤ 2^(0+1))) ∧
    (2 ∉ olderPriorBinaryCountSet 4 0 ∧ (2^0 ≤ (2:Nat) ∧ 2 ≤ 2^(0+1))) := by
  simp only [older_prior_binary_count_set_mem]
  decide

def olderNussleinWidth (k : Nat) : Nat := k.size

theorem older_nusslein_width_minimum (k h : Nat) :
    olderNussleinWidth k ≤ h ↔ k < 2^h := by
  exact Nat.size_le

theorem older_nusslein_width_decreases (k : Nat) (hk : 3 < k) :
    2 ≤ olderNussleinWidth k ∧ olderNussleinWidth k < k := by
  have hp : ∀ j : Nat, 4 ≤ j → j+1 ≤ 2^(j-1) := by
    intro j
    induction j with
    | zero => omega
    | succ j ih =>
      intro hj
      by_cases h : 4 ≤ j
      · have hi := ih h
        have he : j = (j-1)+1 := by omega
        simp only [Nat.add_sub_cancel] at *
        rw [he, Nat.pow_succ]
        omega
      · have he : j=3 := by omega
        subst j
        norm_num
  have hu := (older_nusslein_width_minimum k (k-1)).mpr (by have h := hp k (by omega); omega)
  have hl : 1 < k.size := Nat.lt_size.mpr (by norm_num; omega)
  unfold olderNussleinWidth at *
  omega

def olderNussleinAuxiliaryCount (k : Nat) : Nat :=
  if hk : k ≤ 3 then k/3
  else olderNussleinWidth k + olderNussleinAuxiliaryCount (olderNussleinWidth k)
termination_by k
decreasing_by exact (older_nusslein_width_decreases k (by omega)).2

theorem older_nusslein_recurrence_all_boundaries (k : Nat) :
    olderNussleinAuxiliaryCount k =
      if k ≤ 3 then k/3
      else k.size + olderNussleinAuxiliaryCount k.size := by
  rw [olderNussleinAuxiliaryCount]
  rfl

theorem older_nusslein_historical_counts_four_through_ten :
    ([4, 5, 6, 7, 8, 9, 10] : List Nat).map olderNussleinAuxiliaryCount =
      [4, 4, 4, 4, 8, 8, 8] := by
  have hs (k h : Nat) (lower : 2 ^ h ≤ k) (upper : k < 2 ^ (h + 1)) :
      k.size = h + 1 := by
    have hu := Nat.size_le.mpr upper
    have hl := Nat.lt_size.mpr lower
    omega
  have h3 : olderNussleinAuxiliaryCount 3 = 1 :=
    by rw [older_nusslein_recurrence_all_boundaries]; decide
  have h4 : olderNussleinAuxiliaryCount 4 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 4 2 (by decide) (by decide), h3]
  have h5 : olderNussleinAuxiliaryCount 5 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 5 2 (by decide) (by decide), h3]
  have h6 : olderNussleinAuxiliaryCount 6 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 6 2 (by decide) (by decide), h3]
  have h7 : olderNussleinAuxiliaryCount 7 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 7 2 (by decide) (by decide), h3]
  have h8 : olderNussleinAuxiliaryCount 8 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 8 3 (by decide) (by decide), h4]
  have h9 : olderNussleinAuxiliaryCount 9 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 9 3 (by decide) (by decide), h4]
  have h10 : olderNussleinAuxiliaryCount 10 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 10 3 (by decide) (by decide), h4]
  simp only [List.map_cons, List.map_nil, h4, h5, h6, h7, h8, h9, h10]

theorem older_k_sat_four_to_ten_auxiliary_counts :
    ([4,5,6,7,8,9,10] : List Nat).map (fun k => (k-1).log2)=
      [1,2,2,2,2,3,3] := by
  decide

end CryptoQUBO
