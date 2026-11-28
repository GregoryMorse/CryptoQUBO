module
public import CryptoQUBO.OlderPackedParameterReconstruction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

-- The source objective is unsatisfied-input table weight. It does not measure
-- coefficient support, maxQ, L1, or a global optimum.
def olderPackedModeTableCost {n m : Nat} (f : Assignment n → Bool)
    (table : Assignment n → Fin m → Int) : Int :=
  ((olderSourceTableRows n m).map (fun xj=>if f xj.1 then 0 else table xj.1 xj.2)).sum

def olderPackedModeBooleanCost {n m : Nat} (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) : Int := olderPackedModeTableCost f (fun x j=>bit (g j x))

theorem older_packed_mode_objective_raw {n m : Nat} (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedModeTableCost f (olderPackedRawTable (olderPackedRawUnpack v)) := by
  rw [older_packed_literal_default_objective_exact,olderPackedEmittedDefaultObjective,
    older_packed_emitted_value_list v,older_packed_list_dot_maps]
  have h (s : OlderPackedRawSlot n m) :
      (match s with
        | .inr (.inl xj) => if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n xj.1))=0 then 1 else 0
        | _ => 0)*olderPackedRawUnpack v s=
      (match s with
        | .inr (.inl xj) => if f xj.1 then 0 else olderPackedRawTable (olderPackedRawUnpack v) xj.1 xj.2
        | _ => 0) := by
    rcases s with c|t|p|c|t|p|e|z
    all_goals try simp only [zero_mul]
    have hs := older_source_basenum_unsatisfied_mask f t.1
    cases hf : f t.1
    · have hm := hs.mpr hf
      simp [hm,olderPackedRawTable]
    · have hm : (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n t.1))≠0 := by
        intro hm
        have hh := hs.mp hm
        rw [hf] at hh
        contradiction
      simp [hm]
  calc
    _ = ((olderPackedRawSlots n m).map (fun s=>match s with
      | .inr (.inl xj) => if f xj.1 then 0 else olderPackedRawTable (olderPackedRawUnpack v) xj.1 xj.2
      | _ => 0)).sum := by
        congr 1
        apply List.map_congr_left
        intro s _
        exact h s
    _ = _ := by simp [olderPackedRawSlots,olderSourceSumRows,olderPackedModeTableCost,Function.comp_def]

theorem older_packed_mode_objective_boolean {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedModeBooleanCost f (olderPackedRawG (olderPackedRawUnpack v)) := by
  rw [older_packed_mode_objective_raw]
  unfold olderPackedModeBooleanCost olderPackedModeTableCost
  simp only [older_packed_raw_table_bit _ (older_packed_raw_bounds_binary C _ hb)]

theorem older_packed_mode_boolean_cost_sum {n m : Nat} (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) :
    olderPackedModeBooleanCost f g=∑ x : Assignment n,∑ j : Fin m,if f x then 0 else bit (g j x) := by
  unfold olderPackedModeBooleanCost olderPackedModeTableCost olderSourceTableRows
  exact older_packed_product_list_sum _ _ (older_source_assignments_nodup n) (List.nodup_finRange m)
    (older_source_assignments_complete n) (by intro j;simp) _

theorem older_packed_mode_boolean_cost_nonnegative {n m : Nat} (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) : 0≤olderPackedModeBooleanCost f g := by
  rw [older_packed_mode_boolean_cost_sum]
  apply Finset.sum_nonneg
  intro x _
  apply Finset.sum_nonneg
  intro j _
  cases f x <;> cases g j x <;> simp [bit]

theorem older_packed_mode_boolean_cost_upper {n m : Nat} (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) : olderPackedModeBooleanCost f g≤((2^n*m : Nat) : Int) := by
  unfold olderPackedModeBooleanCost olderPackedModeTableCost
  have h (xj : Assignment n × Fin m) : (if f xj.1 then 0 else bit (g xj.2 xj.1))≤(1 : Int) := by
    cases f xj.1 <;> cases g xj.2 xj.1 <;> simp [bit]
  have hb (l : List (Assignment n × Fin m)) :
      (l.map (fun xj=>if f xj.1 then 0 else bit (g xj.2 xj.1))).sum≤(l.length : Int) := by
    induction l with
    | nil => simp
    | cons a l ih => simp only [List.map_cons,List.sum_cons,List.length_cons,Nat.cast_add,Nat.cast_one];linarith [h a]
  have hl : (olderSourceTableRows n m).length=2^n*m := by
    unfold olderSourceTableRows
    rw [show ((olderSourceAssignments n).product (List.finRange m)).length=
      (olderSourceAssignments n).length*(List.finRange m).length from List.length_product ..]
    rw [older_source_assignments_length,List.length_finRange]
  simpa only [hl] using hb (olderSourceTableRows n m)

theorem older_packed_mode_objective_bounds {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) :
    0≤olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v) ∧
      olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)≤((2^n*m : Nat) : Int) := by
  rw [older_packed_mode_objective_boolean C f v hb]
  exact ⟨older_packed_mode_boolean_cost_nonnegative f _,older_packed_mode_boolean_cost_upper f _⟩

theorem older_packed_mode_none_objective_zero {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hv : olderPackedModeFeasible C coeff known strong none f v) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=0 := by
  rw [older_packed_literal_default_objective_exact]
  exact older_packed_emitted_zero_choice_objective f v
    ((older_packed_mode_program_exact C coeff known strong none f v).mp hv).2.2.2.2


theorem older_packed_mode_known_table {n m : Nat} (f : Assignment n → Bool)
    (subs : List (Assignment n → Bool)) (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hk : olderPackedModeKnownContract f (some subs) v) (x : Assignment n) (j : Fin m)
    (hj : j.val<subs.length) :
    olderPackedRawTable (olderPackedRawUnpack v) x j=bit (subs.get ⟨j.val,hj⟩ x) := by
  have h := hk x ⟨j.val,hj⟩
  simpa only [olderPackedModeTableValue,j.isLt,↓reduceDIte] using h

theorem older_packed_mode_partial_known_objective {n m : Nat} (f : Assignment n → Bool)
    (subs : List (Assignment n → Bool)) (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hk : olderPackedModeKnownContract f (some subs) v) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedModeTableCost f (fun x j=>if h : j.val<subs.length then bit (subs.get ⟨j.val,h⟩ x)
        else olderPackedRawTable (olderPackedRawUnpack v) x j) := by
  rw [older_packed_mode_objective_raw]
  congr 1
  funext x j
  by_cases hj : j.val<subs.length
  · simp only [hj,↓reduceDIte]
    exact older_packed_mode_known_table f subs v hk x j hj
  · simp only [hj,↓reduceDIte]

theorem older_packed_mode_complete_known_objective {n m : Nat} (f : Assignment n → Bool)
    (subs : List (Assignment n → Bool)) (hs : m≤subs.length)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hk : olderPackedModeKnownContract f (some subs) v) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedModeTableCost f (fun x j=>bit (subs.get ⟨j.val,lt_of_lt_of_le j.isLt hs⟩ x)) := by
  rw [older_packed_mode_objective_raw]
  congr 1
  funext x j
  exact older_packed_mode_known_table f subs v hk x j (lt_of_lt_of_le j.isLt hs)

theorem older_packed_mode_complete_known_objective_equal {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (f : Assignment n → Bool) (subs : List (Assignment n → Bool))
    (hs : m≤subs.length) (v w : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hv : olderPackedModeFeasible C coeff known strong (some subs) f v)
    (hw : olderPackedModeFeasible C coeff known strong (some subs) f w) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn w) := by
  have hvk := ((older_packed_mode_program_exact C coeff known strong (some subs) f v).mp hv).2.2.2.2
  have hwk := ((older_packed_mode_program_exact C coeff known strong (some subs) f w).mp hw).2.2.2.2
  rw [older_packed_mode_complete_known_objective f subs hs v hvk,
    older_packed_mode_complete_known_objective f subs hs w hwk]

end CryptoQUBO
