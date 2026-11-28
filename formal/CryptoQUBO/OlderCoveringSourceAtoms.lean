module
public import CryptoQUBO.OlderCoveringSourceRecords
public import CryptoQUBO.OlderCountCapacity
public import Mathlib.Data.Finset.Card
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/- Positive population counts of the actual source algorithm. -/
def olderCoveringSourceCountDomain (n : Nat) : Finset Nat :=
  (Finset.range (n+1)).erase 0

/- The actual membership-pattern atom, including the zero-bit pattern. -/
def olderCoveringSourceAtom (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) : Finset Nat :=
  (olderCoveringSourceCountDomain n).filter
    (fun p => olderCoveringSourceAssignment n choose p = s)

/- Literal repeated intersections and differences of the returned sets. -/
def olderCoveringSourceDecompose (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    List (Fin (olderCoveringSourceWeights n).length) → Finset Nat
  | [] => olderCoveringSourceCountDomain n
  | k::ks => if s k then
      olderCoveringSourceDecompose n choose s ks ∩ olderCoveringSourceSet n choose k
    else olderCoveringSourceDecompose n choose s ks \ olderCoveringSourceSet n choose k

theorem older_covering_source_count_domain_mem (n p : Nat) :
    p ∈ olderCoveringSourceCountDomain n ↔ 1 ≤ p ∧ p ≤ n := by
  simp only [olderCoveringSourceCountDomain, Finset.mem_erase, Finset.mem_range]
  omega

theorem older_covering_source_atom_mem (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) (p : Nat) :
    p ∈ olderCoveringSourceAtom n choose s ↔
      (1 ≤ p ∧ p ≤ n) ∧ olderCoveringSourceAssignment n choose p = s := by
  simp [olderCoveringSourceAtom, older_covering_source_count_domain_mem]

theorem older_covering_source_membership_pattern (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) (p : Nat) :
    olderCoveringSourceAssignment n choose p = s ↔
      ∀ k, (p ∈ olderCoveringSourceSet n choose k ↔ s k = true) := by
  constructor
  · intro h k
    have hk := congrFun h k
    change decide (p ∈ olderCoveringSourceSet n choose k) = s k at hk
    cases hs : s k <;> simp_all
  · intro h
    funext k
    have hk := h k
    change decide (p ∈ olderCoveringSourceSet n choose k) = s k
    cases hs : s k <;> simp_all

theorem older_covering_source_decompose_mem (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length)
    (ks : List (Fin (olderCoveringSourceWeights n).length)) (p : Nat) :
    p ∈ olderCoveringSourceDecompose n choose s ks ↔
      (1 ≤ p ∧ p ≤ n) ∧
        ∀ k ∈ ks, (p ∈ olderCoveringSourceSet n choose k ↔ s k = true) := by
  induction ks with
  | nil => simp [olderCoveringSourceDecompose, older_covering_source_count_domain_mem]
  | cons k ks ih =>
    cases hs : s k <;>
      simp [olderCoveringSourceDecompose, hs, ih, and_assoc, and_left_comm, and_comm]

theorem older_covering_source_atom_eq_decompose (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    olderCoveringSourceAtom n choose s = olderCoveringSourceDecompose n choose s
      (List.finRange (olderCoveringSourceWeights n).length) := by
  ext p
  simp only [older_covering_source_atom_mem, older_covering_source_decompose_mem,
    List.mem_finRange, forall_const, older_covering_source_membership_pattern]

theorem older_covering_source_atoms_partition (n : Nat) (choose : Fin n → Nat)
    (p : Nat) (hp : 1 ≤ p ∧ p ≤ n) :
    ∃! s : Assignment (olderCoveringSourceWeights n).length,
      p ∈ olderCoveringSourceAtom n choose s := by
  refine ⟨olderCoveringSourceAssignment n choose p,
    (older_covering_source_atom_mem n choose _ p).mpr ⟨hp, rfl⟩, ?_⟩
  intro s hs
  exact ((older_covering_source_atom_mem n choose s p).mp hs).2.symm

theorem older_covering_source_atoms_disjoint (n : Nat) (choose : Fin n → Nat)
    (s t : Assignment (olderCoveringSourceWeights n).length) (hst : s ≠ t) :
    Disjoint (olderCoveringSourceAtom n choose s) (olderCoveringSourceAtom n choose t) := by
  apply Finset.disjoint_left.mpr
  intro p hs ht
  exact hst (((older_covering_source_atom_mem n choose s p).mp hs).2.symm.trans
    ((older_covering_source_atom_mem n choose t p).mp ht).2)

theorem older_covering_source_selected_count_zero (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (p : Nat) (hp : 1 ≤ p ∧ p ≤ n) :
    olderKSatPopulationEnergy n (olderCoveringSourceWeights n).length
      (fun k => ((olderCoveringSourceWeights n).get k : Int))
      (olderAuxiliaryTerms n (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int)))
      ((n : Int)*((n : Int)-1)/2) (p : Int)
      (olderCoveringSourceAssignment n choose p) = 0 := by
  let i : Fin n := ⟨p-1, by omega⟩
  have hi : i.val+1 = p := by dsimp [i]; omega
  have hz := (hc i).2
  rw [hi, older_covering_source_diagnostic_eq n p _ hn] at hz
  unfold correctedCoveringDiagnosticEnergy at hz
  rw [← hi, older_covering_source_assignment_at n hn]
  simpa only [hi, Int.neg_eq_zero] using hz

theorem older_covering_source_atom_two_roots (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (s : Assignment (olderCoveringSourceWeights n).length) (p : Nat)
    (hp : p ∈ olderCoveringSourceAtom n choose s) :
    (p : Int) = (n : Int)-1-weightedSum (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int)) s ∨
      (p : Int) = (n : Int)-weightedSum (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int)) s := by
  obtain ⟨hb, he⟩ := (older_covering_source_atom_mem n choose s p).mp hp
  have hz := older_covering_source_selected_count_zero n hn choose hc p hb
  rw [he] at hz
  exact (older_covering_fixed_mask_two_roots n _ _ (p : Int) s).mp hz

theorem older_covering_source_atom_card_le_two (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    (olderCoveringSourceAtom n choose s).card ≤ 2 := by
  let r : Int := (n : Int)-1-weightedSum (olderCoveringSourceWeights n).length
    (fun k => ((olderCoveringSourceWeights n).get k : Int)) s
  have hsub : olderCoveringSourceAtom n choose s ⊆ {r.toNat, (r+1).toNat} := by
    intro p hp
    rcases older_covering_source_atom_two_roots n hn choose hc s p hp with h|h
    · have he : p = r.toNat := by
        have hi := congrArg Int.toNat h
        simpa [r] using hi
      simp [he]
    · have he : (p : Int) = r+1 := by
        calc
          (p : Int) = (n : Int)-weightedSum (olderCoveringSourceWeights n).length
            (fun k => ((olderCoveringSourceWeights n).get k : Int)) s := h
          _ = r+1 := by dsimp only [r]; omega
      have ht : p = (r+1).toNat := by
        have hi := congrArg Int.toNat he
        simpa using hi
      simp [ht]
  exact (Finset.card_le_card hsub).trans Finset.card_le_two

theorem older_covering_source_nonempty_atom_card (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (s : Assignment (olderCoveringSourceWeights n).length)
    (hs : (olderCoveringSourceAtom n choose s).Nonempty) :
    (olderCoveringSourceAtom n choose s).card = 1 ∨
      (olderCoveringSourceAtom n choose s).card = 2 := by
  have hb := older_covering_source_atom_card_le_two n hn choose hc s
  have hp := Finset.card_pos.mpr hs
  omega

theorem older_covering_source_atoms_full_parent (n : Nat) (hn : 3 ≤ n) :
    ∃ choose : Fin n → Nat, OlderCoveringSourceSelector n choose ∧
      (∀ s : Assignment (olderCoveringSourceWeights n).length,
        olderCoveringSourceAtom n choose s = olderCoveringSourceDecompose n choose s
          (List.finRange (olderCoveringSourceWeights n).length)) ∧
      (∀ s : Assignment (olderCoveringSourceWeights n).length,
        (olderCoveringSourceAtom n choose s).Nonempty →
          (olderCoveringSourceAtom n choose s).card = 1 ∨
          (olderCoveringSourceAtom n choose s).card = 2) ∧
      (∀ p : Nat, 1 ≤ p ∧ p ≤ n →
        ∃! s : Assignment (olderCoveringSourceWeights n).length,
          p ∈ olderCoveringSourceAtom n choose s) ∧
      (∀ s : Assignment (olderCoveringSourceWeights n).length, ∀ p : Nat,
        p ∈ olderCoveringSourceAtom n choose s ↔
          (1 ≤ p ∧ p ≤ n) ∧
            ∀ k, (p ∈ olderCoveringSourceSet n choose k ↔ s k = true)) ∧
      (∀ x : Assignment n,
        (olderCoveringSourceQubo n).eval
          (joinAssignment x (olderCoveringSourceAssignment n choose (population n x))) = 0 ↔
          disjunction n x = true) := by
  obtain ⟨choose, hc⟩ := older_covering_source_selector_exists n hn
  refine ⟨choose, hc, older_covering_source_atom_eq_decompose n choose,
    fun s hs => older_covering_source_nonempty_atom_card n hn choose hc s hs,
    older_covering_source_atoms_partition n choose, ?_,
    older_covering_source_chosen_zero_iff n hn choose hc⟩
  intro s p
  rw [older_covering_source_atom_mem, older_covering_source_membership_pattern]

end CryptoQUBO
