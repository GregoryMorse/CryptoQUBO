module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Finset.Lattice.Basic
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange

/-! A positive population count belongs to a membership-pattern atom exactly
when it survives the intersections and differences directed by that pattern.
The returned sets use the source bit tests and the source weight loop. -/

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

def OlderCoveringSourceState := List Nat × Nat × Nat

def olderCoveringSourceStep (s : OlderCoveringSourceState) : OlderCoveringSourceState :=
  if s.2.2 = 0 then s else
    let w := s.1.getD s.2.1 0
    if w < s.2.2 then
      (s.1.set s.2.1 (2*w), s.2.1-1, s.2.2-w)
    else
      (s.1.set s.2.1 (w+s.2.2), s.2.1, 0)

def olderCoveringSourceRun : Nat → OlderCoveringSourceState → OlderCoveringSourceState
  | 0,s => s
  | fuel+1,s =>
    if s.2.2 = 0 then s else olderCoveringSourceRun fuel (olderCoveringSourceStep s)

-- Use the same core power instance as the source loop and its bit tests.
local notation "powTwo" =>
  @HPow.hPow Nat Nat Nat (@instHPow Nat Nat (@instPowNat Nat instNatPowNat)) 2

def olderCoveringSourceInitial (n : Nat) : OlderCoveringSourceState :=
  (((List.range (n-1).log2).reverse.map (fun i => powTwo i)),
    (n-1).log2-1, n-1-powTwo (n-1).log2)

def olderCoveringSourceWeights (n : Nat) : List Nat :=
  (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).1

def olderCoveringSourceSet (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) : Finset Nat :=
  ((Finset.univ : Finset (Fin n)).filter
    (fun i => (choose i &&& powTwo k.val) ≠ 0)).image (fun i => i.val+1)

def olderCoveringSourceAssignment (n : Nat) (choose : Fin n → Nat)
    (p : Nat) : Assignment (olderCoveringSourceWeights n).length :=
  fun k => decide (p ∈ olderCoveringSourceSet n choose k)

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

end CryptoQUBO
