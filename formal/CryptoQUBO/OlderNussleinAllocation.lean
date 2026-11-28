module
public import CryptoQUBO.Basic
public import Mathlib.Data.Nat.Size
public import Mathlib.Data.Fintype.Sum
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Fintype.Sigma
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Tactic.NormNum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Cited Algorithm1 uses the CEILING logarithm, not Python bit_length(k+1).
def olderNussleinWidth (k : Nat) : Nat := k.size

theorem older_nusslein_width_capacity (k : Nat) : k < 2^olderNussleinWidth k := by
  exact Nat.lt_size_self k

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

-- The manuscript's full natural-number recurrence; 0/1 are an explicit
-- totalization. The cited Algorithm1's supported initial domain is k>=2.
def olderNussleinAuxiliaryCount (k : Nat) : Nat :=
  if hk : k ≤ 3 then k/3
  else olderNussleinWidth k + olderNussleinAuxiliaryCount (olderNussleinWidth k)
termination_by k
decreasing_by exact (older_nusslein_width_decreases k (by omega)).2

-- Each positive list entry is one fresh allocation block. Base2 allocates
-- nothing; base3 allocates its separate clause ancilla, exactly as lines5--15.
def olderNussleinAllocationBlocks (k : Nat) : List Nat :=
  if _hk : k ≤ 3 then if k=3 then [1] else []
  else olderNussleinWidth k :: olderNussleinAllocationBlocks (olderNussleinWidth k)
termination_by k
decreasing_by exact (older_nusslein_width_decreases k (by omega)).2

def olderNussleinClauseAuxiliary (k : Nat) :=
  (j : Fin (olderNussleinAllocationBlocks k).length) ×
    Fin ((olderNussleinAllocationBlocks k).get j)

def olderNussleinFamilyAuxiliary (m k : Nat) := Fin m × olderNussleinClauseAuxiliary k

def olderNussleinFamilyVariables (n m k : Nat) :=
  Fin n ⊕ olderNussleinFamilyAuxiliary m k

theorem older_nusslein_recurrence_all_boundaries (k : Nat) :
    olderNussleinAuxiliaryCount k =
      if k ≤ 3 then k/3
      else k.size + olderNussleinAuxiliaryCount k.size := by
  rw [olderNussleinAuxiliaryCount]
  rfl

theorem older_nusslein_source_base_cases :
    olderNussleinAuxiliaryCount 0=0 ∧ olderNussleinAuxiliaryCount 1=0 ∧
    olderNussleinAuxiliaryCount 2=0 ∧ olderNussleinAuxiliaryCount 3=1 ∧
    olderNussleinAllocationBlocks 2=[] ∧ olderNussleinAllocationBlocks 3=[1] := by
  norm_num [olderNussleinAuxiliaryCount, olderNussleinAllocationBlocks]

theorem older_nusslein_source_recursive_allocation (k : Nat) (hk : 3 < k) :
    2 ≤ olderNussleinWidth k ∧ olderNussleinWidth k < k ∧
    olderNussleinAllocationBlocks k =
      olderNussleinWidth k :: olderNussleinAllocationBlocks (olderNussleinWidth k) ∧
    olderNussleinAuxiliaryCount k =
      olderNussleinWidth k + olderNussleinAuxiliaryCount (olderNussleinWidth k) := by
  have hd := older_nusslein_width_decreases k hk
  exact ⟨hd.1,hd.2,by rw [olderNussleinAllocationBlocks];simp [show ¬k≤3 by omega],
    by rw [olderNussleinAuxiliaryCount];simp [show ¬k≤3 by omega]⟩

theorem older_nusslein_blocks_sum (k : Nat) :
    (olderNussleinAllocationBlocks k).sum = olderNussleinAuxiliaryCount k := by
  induction k using Nat.strong_induction_on with
  | h k ih =>
    by_cases hk : k ≤ 3
    · rw [olderNussleinAllocationBlocks, olderNussleinAuxiliaryCount]
      have hb : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
      rcases hb with h | h | h | h <;> subst k <;> simp
    · have hd := older_nusslein_width_decreases k (by omega)
      rw [olderNussleinAllocationBlocks, olderNussleinAuxiliaryCount]
      simp only [hk, ↓reduceDIte, List.sum_cons, ih _ hd.2]

theorem older_nusslein_clause_auxiliary_card (k : Nat) :
    @Fintype.card (olderNussleinClauseAuxiliary k)
      (inferInstanceAs (Fintype ((j : Fin (olderNussleinAllocationBlocks k).length) ×
        Fin ((olderNussleinAllocationBlocks k).get j)))) = olderNussleinAuxiliaryCount k := by
  classical
  change Fintype.card ((j : Fin (olderNussleinAllocationBlocks k).length) ×
    Fin ((olderNussleinAllocationBlocks k).get j)) = olderNussleinAuxiliaryCount k
  rw [Fintype.card_sigma]
  simp only [Fintype.card_fin]
  rw [←List.sum_ofFn (f := fun j : Fin (olderNussleinAllocationBlocks k).length =>
    (olderNussleinAllocationBlocks k).get j), List.ofFn_get]
  exact older_nusslein_blocks_sum k

theorem older_nusslein_family_auxiliary_and_total_card (n m k : Nat) :
    @Fintype.card (olderNussleinFamilyAuxiliary m k)
      (inferInstanceAs (Fintype (Fin m × ((j : Fin (olderNussleinAllocationBlocks k).length) ×
        Fin ((olderNussleinAllocationBlocks k).get j))))) = m * olderNussleinAuxiliaryCount k ∧
    @Fintype.card (olderNussleinFamilyVariables n m k)
      (inferInstanceAs (Fintype (Fin n ⊕ (Fin m × ((j : Fin (olderNussleinAllocationBlocks k).length) ×
        Fin ((olderNussleinAllocationBlocks k).get j)))))) = n + m * olderNussleinAuxiliaryCount k := by
  change Fintype.card (Fin m × ((j : Fin (olderNussleinAllocationBlocks k).length) ×
      Fin ((olderNussleinAllocationBlocks k).get j))) = m * olderNussleinAuxiliaryCount k ∧
    Fintype.card (Fin n ⊕ (Fin m × ((j : Fin (olderNussleinAllocationBlocks k).length) ×
      Fin ((olderNussleinAllocationBlocks k).get j)))) = n + m * olderNussleinAuxiliaryCount k
  have hc := older_nusslein_clause_auxiliary_card k
  change Fintype.card ((j : Fin (olderNussleinAllocationBlocks k).length) ×
    Fin ((olderNussleinAllocationBlocks k).get j)) = olderNussleinAuxiliaryCount k at hc
  simp only [Fintype.card_sum, Fintype.card_prod, Fintype.card_fin, hc, and_self]

theorem older_nusslein_allocation_disjoint (m k : Nat)
    (i j : Fin m) (a b : olderNussleinClauseAuxiliary k) (h : i ≠ j) :
    (i,a) ≠ (j,b) := by
  intro he
  exact h (congrArg Prod.fst he)

end CryptoQUBO
