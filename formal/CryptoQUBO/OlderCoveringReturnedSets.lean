module
public import CryptoQUBO.OlderCoveringSelection
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Fintype.Basic
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def OlderCoveringZeroSelector (n : Nat) (choose : Fin n → Nat) : Prop :=
  ∀ i, choose i < 2^(olderComputedCoveringWeights n).length ∧
    correctedCoveringDiagnosticEnergy n (olderComputedCoveringWeights n)
      (i.val+1) (choose i) = 0

def olderCoveringReturnedSet (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderComputedCoveringWeights n).length) : Finset Nat :=
  ((Finset.univ : Finset (Fin n)).filter
    (fun i => (choose i &&& 2^k.val) ≠ 0)).image (fun i => i.val+1)

def olderCoveringReturnedAssignment (n : Nat) (choose : Fin n → Nat)
    (p : Nat) : Assignment (olderComputedCoveringWeights n).length :=
  fun k => decide (p ∈ olderCoveringReturnedSet n choose k)

theorem older_covering_returned_set_mem (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderComputedCoveringWeights n).length) (p : Nat) :
    p ∈ olderCoveringReturnedSet n choose k ↔
      ∃ i : Fin n, p = i.val+1 ∧ (choose i &&& 2^k.val) ≠ 0 := by
  simp only [olderCoveringReturnedSet, Finset.mem_image, Finset.mem_filter,
    Finset.mem_univ, true_and]
  constructor
  · rintro ⟨i, hi, hp⟩
    exact ⟨i, hp.symm, hi⟩
  · rintro ⟨i, hp, hi⟩
    exact ⟨i, hi, hp.symm⟩

theorem older_covering_returned_set_bounds (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderComputedCoveringWeights n).length) (p : Nat)
    (hp : p ∈ olderCoveringReturnedSet n choose k) :
    1 ≤ p ∧ p ≤ n := by
  obtain ⟨i, hi, _⟩ := (older_covering_returned_set_mem n choose k p).mp hp
  have hb := i.isLt
  omega

theorem older_covering_returned_assignment_at (n : Nat) (choose : Fin n → Nat)
    (i : Fin n) :
    olderCoveringReturnedAssignment n choose (i.val+1) =
      coveringSourceBits (olderComputedCoveringWeights n).length (choose i) := by
  funext k
  change decide ((i.val+1) ∈ olderCoveringReturnedSet n choose k) =
    Nat.testBit (choose i) k.val
  have hm : (i.val+1) ∈ olderCoveringReturnedSet n choose k ↔
      Nat.testBit (choose i) k.val = true := by
    rw [older_covering_returned_set_mem]
    constructor
    · rintro ⟨j, hj, hb⟩
      have hji : j = i := Fin.ext (by omega)
      subst j
      exact (covering_source_bitmask_iff _ _).mp hb
    · intro hb
      exact ⟨i, rfl, (covering_source_bitmask_iff _ _).mpr hb⟩
  cases hb : Nat.testBit (choose i) k.val <;> simp_all

theorem older_covering_zero_selector_exists (n : Nat) (hn : 3 ≤ n) :
    ∃ choose : Fin n → Nat, OlderCoveringZeroSelector n choose := by
  have rows : ∀ i : Fin n, ∃ j : Nat,
      j < 2^(olderComputedCoveringWeights n).length ∧
      correctedCoveringDiagnosticEnergy n (olderComputedCoveringWeights n)
        (i.val+1) j = 0 := by
    intro i
    have hz := older_corrected_diagnostic_row_contains_zero n (i.val+1) hn
      (by omega) (by have h := i.isLt; omega)
    obtain ⟨j, hj, he⟩ := List.mem_map.mp hz
    exact ⟨j, List.mem_range.mp hj, he⟩
  classical
  exact ⟨fun i => Classical.choose (rows i), fun i => Classical.choose_spec (rows i)⟩

theorem older_covering_returned_count_zero (n : Nat) (choose : Fin n → Nat)
    (hc : OlderCoveringZeroSelector n choose) (i : Fin n) :
    olderKSatPopulationEnergy n (olderComputedCoveringWeights n).length
      (fun k => ((olderComputedCoveringWeights n).get k : Int))
      (olderAuxiliaryTerms n (olderComputedCoveringWeights n).length
        (fun k => ((olderComputedCoveringWeights n).get k : Int)))
      ((n : Int)*((n : Int)-1)/2) (i.val+1 : Nat)
      (olderCoveringReturnedAssignment n choose (i.val+1)) = 0 := by
  rw [older_covering_returned_assignment_at]
  have hz := (hc i).2
  unfold correctedCoveringDiagnosticEnergy at hz
  omega

theorem older_covering_returned_satisfying_zero (n : Nat) (choose : Fin n → Nat)
    (hc : OlderCoveringZeroSelector n choose) (x : Assignment n)
    (hx : disjunction n x = true) :
    (olderComputedCoveringQubo n).eval
      (joinAssignment x (olderCoveringReturnedAssignment n choose (population n x))) = 0 := by
  have hp := (population_positive_iff n x).mpr hx
  have hb := population_bound n x
  let i : Fin n := ⟨population n x-1, by omega⟩
  have hi : i.val+1 = population n x := by dsimp [i]; omega
  have hz := older_covering_returned_count_zero n choose hc i
  rw [hi] at hz
  simpa only [olderComputedCoveringQubo, coveringListQubo,
    older_k_sat_qubo_population] using hz

theorem older_covering_returned_zero_iff (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringZeroSelector n choose)
    (x : Assignment n) :
    (olderComputedCoveringQubo n).eval
      (joinAssignment x (olderCoveringReturnedAssignment n choose (population n x))) = 0 ↔
      disjunction n x = true := by
  constructor
  · intro hz
    exact ((older_computed_covering_encodes n hn).zero_iff x).mp ⟨_, hz⟩
  · exact older_covering_returned_satisfying_zero n choose hc x

theorem older_covering_returned_complete_contract (n : Nat) (hn : 3 ≤ n) :
    ∃ choose : Fin n → Nat, OlderCoveringZeroSelector n choose ∧
      (∀ x : Assignment n,
        (olderComputedCoveringQubo n).eval
          (joinAssignment x (olderCoveringReturnedAssignment n choose (population n x))) = 0 ↔
          disjunction n x = true) ∧
      RealizesCost
        (fun (x : Assignment n) (s : Assignment (olderComputedCoveringWeights n).length) =>
          (olderComputedCoveringQubo n).eval (joinAssignment x s))
        (fun x => if disjunction n x then 0 else 1) ∧
      (olderComputedCoveringWeights n).length = (n-1).log2 ∧
      (∀ m (q : Quadratic (n+m)),
        Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
          (fun x => disjunction n x = true) → (olderComputedCoveringWeights n).length ≤ m) := by
  obtain ⟨choose, hc⟩ := older_covering_zero_selector_exists n hn
  exact ⟨choose, hc, older_covering_returned_zero_iff n hn choose hc,
    older_computed_covering_realizes_cost n hn, older_computed_covering_auxiliary_count n,
    (older_computed_covering_optimal n hn).2⟩

end CryptoQUBO
