module
public import Std
public import Mathlib.Data.Nat.Size
public import Mathlib.Data.Fintype.Sum
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Fintype.Sigma
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Tactic.NormNum
/-! P21: actual cited recursive allocation and corrected count comparison.
A(k) retains source allocation blocks/cardinalities; L(k)=floor(log2(k-1)).
Strict and unbounded additive savings coexist with the same logarithmic order.
Full parameter domains and base cases retained;0/1 totalize the count definition.
No unrestricted/global auxiliary optimum or asymptotic order improvement.
Ordinary complete proofs; no project imports, proof holes or new axioms. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega

theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) := by
  by_cases htwo : 2 ≤ value
  · have hq : 0 < value / 2 := by omega
    obtain ⟨hl, hu⟩ := log2_power_bracket (value / 2) hq
    have he : value.log2 = (value / 2).log2 + 1 := by
      rw [Nat.log2_def, ite_eq_left htwo]
    rw [he]
    simp only [Nat.pow_succ] at hu ⊢
    omega
  · have h1 : value = 1 := by omega
    subst value
    decide
decreasing_by exact Nat.log2_terminates _ htwo

theorem power_two_monotone (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    subst a
    decide
  | succ b ih =>
    by_cases he : a = b + 1
    · subst a; exact Nat.le_refl _
    · have hab : a ≤ b := by omega
      have hp := ih hab
      simp only [Nat.pow_succ]
      omega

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

def olderNussleinAuxiliaryCount (k : Nat) : Nat :=
  if hk : k ≤ 3 then k/3
  else olderNussleinWidth k + olderNussleinAuxiliaryCount (olderNussleinWidth k)
termination_by k
decreasing_by exact (older_nusslein_width_decreases k (by omega)).2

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

theorem older_nusslein_floor_log_below_width (k : Nat) (hk : 2≤k) :
    (k-1).log2<k.size := by
  have h := (log2_power_bracket (k-1) (by omega)).1
  apply Nat.lt_size.mpr
  omega

theorem older_nusslein_count_floor_log_lower (k : Nat) :
    (k-1).log2≤olderNussleinAuxiliaryCount k := by
  by_cases hk : k≤3
  · have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
    rcases h with h|h|h|h <;> subst k <;>
      rw [older_nusslein_recurrence_all_boundaries] <;> decide
  · have h := older_nusslein_floor_log_below_width k (by omega)
    rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right hk]
    omega

theorem older_nusslein_recursive_allocation_saving (k : Nat) (hk : 4≤k) :
    (k-1).log2+olderNussleinAuxiliaryCount k.size<olderNussleinAuxiliaryCount k := by
  have h := older_nusslein_floor_log_below_width k (by omega)
  rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right (by omega : ¬k≤3)]
  omega

theorem older_nusslein_clause_strict_reduction (k : Nat) (hk : 4≤k) :
    (k-1).log2<olderNussleinAuxiliaryCount k := by
  have h := older_nusslein_recursive_allocation_saving k hk
  omega

theorem older_nusslein_additive_saving_threshold (r k : Nat)
    (hk : 2^(2^r+2)≤k) :
    (k-1).log2+r<olderNussleinAuxiliaryCount k := by
  have hpos := power_two_positive r
  have hw : 2^r+2<k.size := Nat.lt_size.mpr hk
  have hp : 4≤2^(2^r+2) := by
    have h := power_two_monotone 2 (2^r+2) (by omega)
    exact h
  have hk4 : 4≤k := by omega
  have hl := older_nusslein_count_floor_log_lower k.size
  have hbr := (log2_power_bracket (k.size-1) (by omega)).2
  have hr : r≤(k.size-1).log2 := by
    by_contra h
    have he : (k.size-1).log2+1≤r := by omega
    have hpow := power_two_monotone ((k.size-1).log2+1) r he
    omega
  have hs := older_nusslein_recursive_allocation_saving k hk4
  omega

theorem older_nusslein_additive_saving_unbounded :
    ∀ r : Nat, ∃ K : Nat, ∀ k : Nat, K≤k →
      (k-1).log2+r<olderNussleinAuxiliaryCount k := by
  intro r
  exact ⟨2^(2^r+2),fun k hk => older_nusslein_additive_saving_threshold r k hk⟩

theorem older_nusslein_family_strict_reduction (n m k : Nat)
    (hm : 0<m) (hk : 4≤k) :
    n+m*(k-1).log2<n+m*olderNussleinAuxiliaryCount k := by
  have h := Nat.mul_lt_mul_of_pos_left (older_nusslein_clause_strict_reduction k hk) hm
  omega

theorem older_bit_width_linear_below_power (s : Nat) (hs : 4≤s) :
    2*s≤2^(s-1) := by
  induction s with
  | zero => omega
  | succ s ih =>
    by_cases h : 4≤s
    · have hi := ih h
      have he : s=(s-1)+1 := by omega
      have hp : 2^s=2*2^(s-1) := by
        conv_lhs => rw [he]
        rw [Nat.pow_succ]
        omega
      simp only [Nat.add_sub_cancel] at *
      rw [hp]
      omega
    · have he : s=3 := by omega
      subst s
      decide

theorem older_nusslein_allocation_at_most_arity (k : Nat) :
    olderNussleinAuxiliaryCount k≤k := by
  rcases older_nusslein_source_base_cases with ⟨h0,h1,h2,h3,_⟩
  have hf (j : Nat) (hj : 4≤j) (hj' : j≤7) : olderNussleinAuxiliaryCount j=4 := by
    have hu : j.size≤3 := Nat.size_le.mpr (by norm_num; omega)
    have hl : 2<j.size := Nat.lt_size.mpr (by norm_num; omega)
    have hs : j.size=3 := by omega
    rw [older_nusslein_recurrence_all_boundaries j,
      ite_eq_right (by omega : ¬j≤3),hs,h3]
  induction k using Nat.strong_induction_on with
  | h k ih =>
    by_cases hsmall : k≤7
    · by_cases hthree : k≤3
      · have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
        rcases h with h|h|h|h <;> subst k <;>
          simp only [h0,h1,h2,h3] <;> decide
      · rw [hf k (by omega) hsmall]
        omega
    · have hk : 8≤k := by omega
      have hd := older_nusslein_width_decreases k (by omega)
      have hi := ih k.size hd.2
      have hs : 4≤k.size := by
        have h : 3<k.size := Nat.lt_size.mpr hk
        omega
      have hp : 2^(k.size-1)≤k := Nat.lt_size.mp (by omega)
      have hb := older_bit_width_linear_below_power k.size hs
      rw [older_nusslein_recurrence_all_boundaries k,
        ite_eq_right (by omega : ¬k≤3)]
      omega

theorem older_nusslein_allocation_at_most_twice_width (k : Nat) :
    olderNussleinAuxiliaryCount k≤2*k.size := by
  by_cases hk : k≤3
  · rcases older_nusslein_source_base_cases with ⟨h0,h1,h2,h3,_⟩
    have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
    rcases h with h|h|h|h
    · subst k; rw [h0]; omega
    · subst k; rw [h1]; omega
    · subst k; rw [h2]; omega
    · subst k; rw [h3]
      have hs : 0<(3 : Nat).size := Nat.size_pos.mpr (by decide)
      omega
  · have hi := older_nusslein_allocation_at_most_arity k.size
    rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right hk]
    omega

theorem older_bit_width_le_floor_log_plus_two (k : Nat) (hk : 2≤k) :
    k.size≤(k-1).log2+2 := by
  have hu := (log2_power_bracket (k-1) (by omega)).2
  have hp := power_two_positive ((k-1).log2+1)
  apply Nat.size_le.mpr
  have he : (k-1).log2+2=((k-1).log2+1)+1 := by omega
  rw [he,Nat.pow_succ]
  omega

theorem older_nusslein_same_order_count_bounds (k : Nat) (hk : 4≤k) :
    (k-1).log2≤olderNussleinAuxiliaryCount k ∧
    olderNussleinAuxiliaryCount k≤6*(k-1).log2 := by
  have hu := older_nusslein_allocation_at_most_twice_width k
  have hw := older_bit_width_le_floor_log_plus_two k (by omega)
  have hbr := (log2_power_bracket (k-1) (by omega)).2
  have hl : 1≤(k-1).log2 := by
    by_cases hz : (k-1).log2=0
    · rw [hz] at hbr
      norm_num at hbr
      omega
    · omega
  exact ⟨older_nusslein_count_floor_log_lower k,by omega⟩

theorem older_nusslein_growing_saving_same_order (r k : Nat)
    (hk : 2^(2^r+2)≤k) :
    (k-1).log2+r<olderNussleinAuxiliaryCount k ∧
    olderNussleinAuxiliaryCount k≤6*(k-1).log2 := by
  have hp := power_two_positive r
  have h : 4≤2^(2^r+2) := power_two_monotone 2 (2^r+2) (by omega)
  exact ⟨older_nusslein_additive_saving_threshold r k hk,
    (older_nusslein_same_order_count_bounds k (by omega)).2⟩

end CryptoQUBO
