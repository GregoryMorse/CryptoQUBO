module
public import CryptoQUBO.FixedNimplyTableSupportBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def tableAbsFold (ls : List Int) (b : Nat) : Nat :=
  ls.foldl (fun bound v => max bound v.natAbs) b

theorem table_abs_fold_ge (ls : List Int) (b : Nat) : b ≤ tableAbsFold ls b := by
  induction ls generalizing b with
  | nil => simp [tableAbsFold]
  | cons v ls ih =>
    change b ≤ tableAbsFold ls (max b v.natAbs)
    exact Nat.le_trans (Nat.le_max_left b v.natAbs) (ih _)

theorem table_abs_fold_zero (ls : List Int) (b : Nat) (h : tableAbsFold ls b = 0) :
    ∀ v ∈ ls, v = 0 := by
  induction ls generalizing b with
  | nil => simp
  | cons v ls ih =>
    change tableAbsFold ls (max b v.natAbs) = 0 at h
    have hmax := table_abs_fold_ge ls (max b v.natAbs)
    rw [h] at hmax
    have hvle := Nat.le_max_right b v.natAbs
    have hvabs : v.natAbs = 0 := by omega
    have hv : v = 0 := Int.natAbs_eq_zero.mp hvabs
    intro w hw
    rcases List.mem_cons.mp hw with rfl | hw
    · exact hv
    · exact ih _ h w hw

theorem qubo_nonzero_support_coefficient_bound (q : Quadratic 4)
    (hs : 0 < quboSupportSize q) : 1 ≤ quboCoefficientBound q := by
  by_contra h
  have hb : quboCoefficientBound q = 0 := by omega
  have hz : ∀ v ∈ quboNonconstantCoefficients q, v = 0 :=
    table_abs_fold_zero _ 0 hb
  have hnil : (quboNonconstantCoefficients q).filter (fun v => v != 0) = [] := by
    apply List.filter_eq_nil_iff.mpr
    intro v hv
    simp [hz v hv]
  simp [quboSupportSize, hnil] at hs

theorem fixedNimplyRow1_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause01Predicate))
    (hw : ∀ a b c, olderSharedClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause01Witness a b c)) = 0) :
    quboSupportSize olderSharedClause01Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause01_coefficient_metrics.1]
  exact fixedNimplyRow1_minimum_qubo_support q henc hw

theorem fixedNimplyRow1_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause01Predicate))
    (hw : ∀ a b c, olderSharedClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause01Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause01Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause01_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow1_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow2_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause02Predicate))
    (hw : ∀ a b c, olderSharedClause02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause02Witness a b c)) = 0) :
    quboSupportSize olderSharedClause02Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause02_coefficient_metrics.1]
  exact fixedNimplyRow2_minimum_qubo_support q henc hw

theorem fixedNimplyRow2_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause02Predicate))
    (hw : ∀ a b c, olderSharedClause02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause02Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause02Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause02_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow2_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow3_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause03Predicate))
    (hw : ∀ a b c, olderSharedClause03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause03Witness a b c)) = 0) :
    quboSupportSize olderSharedClause03Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause03_coefficient_metrics.1]
  exact fixedNimplyRow3_minimum_qubo_support q henc hw

theorem fixedNimplyRow3_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause03Predicate))
    (hw : ∀ a b c, olderSharedClause03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause03Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause03Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause03_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow3_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow4_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause04Predicate))
    (hw : ∀ a b c, olderSharedClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause04Witness a b c)) = 0) :
    quboSupportSize olderSharedClause04Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause04_coefficient_metrics.1]
  exact fixedNimplyRow4_minimum_qubo_support q henc hw

theorem fixedNimplyRow4_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause04Predicate))
    (hw : ∀ a b c, olderSharedClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause04Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause04Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause04_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow4_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow5_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause05Predicate))
    (hw : ∀ a b c, olderSharedClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause05Witness a b c)) = 0) :
    quboSupportSize olderSharedClause05Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause05_coefficient_metrics.1]
  exact fixedNimplyRow5_minimum_qubo_support q henc hw

theorem fixedNimplyRow5_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause05Predicate))
    (hw : ∀ a b c, olderSharedClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause05Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause05Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause05_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow5_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow6_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause06Predicate))
    (hw : ∀ a b c, olderSharedClause06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause06Witness a b c)) = 0) :
    quboSupportSize olderSharedClause06Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause06_coefficient_metrics.1]
  exact fixedNimplyRow6_minimum_qubo_support q henc hw

theorem fixedNimplyRow6_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause06Predicate))
    (hw : ∀ a b c, olderSharedClause06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause06Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause06Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause06_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow6_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow7_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause07Predicate))
    (hw : ∀ a b c, olderSharedClause07Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause07Witness a b c)) = 0) :
    quboSupportSize olderSharedClause07Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause07_coefficient_metrics.1]
  exact fixedNimplyRow7_minimum_qubo_support q henc hw

theorem fixedNimplyRow7_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause07Predicate))
    (hw : ∀ a b c, olderSharedClause07Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause07Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause07Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause07_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow7_minimum_qubo_support q henc hw
  omega

theorem fixedNimplyRow8_printed_support_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause08Predicate))
    (hw : ∀ a b c, olderSharedClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause08Witness a b c)) = 0) :
    quboSupportSize olderSharedClause08Qubo ≤ quboSupportSize q := by
  rw [olderSharedClause08_coefficient_metrics.1]
  exact fixedNimplyRow8_minimum_qubo_support q henc hw

theorem fixedNimplyRow8_printed_magnitude_optimal (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause08Predicate))
    (hw : ∀ a b c, olderSharedClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause08Witness a b c)) = 0) :
    quboCoefficientBound olderSharedClause08Qubo ≤ quboCoefficientBound q := by
  rw [olderSharedClause08_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := fixedNimplyRow8_minimum_qubo_support q henc hw
  omega


def fixedNimplyPrintedQubos : Fin 8 → Quadratic 4 := ![olderSharedClause01Qubo, olderSharedClause02Qubo, olderSharedClause03Qubo, olderSharedClause04Qubo, olderSharedClause05Qubo, olderSharedClause06Qubo, olderSharedClause07Qubo, olderSharedClause08Qubo]
def fixedNimplyTablePredicates : Fin 8 → Bool → Bool → Bool → Bool := ![olderSharedClause01Predicate, olderSharedClause02Predicate, olderSharedClause03Predicate, olderSharedClause04Predicate, olderSharedClause05Predicate, olderSharedClause06Predicate, olderSharedClause07Predicate, olderSharedClause08Predicate]
def fixedNimplyExpectedSupports : Fin 8 → Nat := ![6, 6, 8, 6, 7, 5, 5, 5]
theorem fixed_nimply_printed_support_counts :
    List.ofFn (fun i => quboSupportSize (fixedNimplyPrintedQubos i)) = [6, 6, 8, 6, 7, 5, 5, 5] := by decide

theorem fixed_nimply_profile_support_bounds (qs : Fin 8 → Quadratic 4)
    (henc : ∀ i, Encodes (ternaryTableEnergy (qs i)) (ternaryTablePredicate (fixedNimplyTablePredicates i)))
    (hw : ∀ i a b c, fixedNimplyTablePredicates i a b c = true →
      (qs i).eval (ternaryAuxiliaryAssignment a b c (a && !b)) = 0) :
    ∀ i, fixedNimplyExpectedSupports i ≤ quboSupportSize (qs i) := by
  intro i
  fin_cases i
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow1_minimum_qubo_support (qs 0)
      (by simpa [fixedNimplyTablePredicates] using henc 0)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause01Witness] using hw 0)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow2_minimum_qubo_support (qs 1)
      (by simpa [fixedNimplyTablePredicates] using henc 1)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause02Witness] using hw 1)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow3_minimum_qubo_support (qs 2)
      (by simpa [fixedNimplyTablePredicates] using henc 2)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause03Witness] using hw 2)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow4_minimum_qubo_support (qs 3)
      (by simpa [fixedNimplyTablePredicates] using henc 3)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause04Witness] using hw 3)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow5_minimum_qubo_support (qs 4)
      (by simpa [fixedNimplyTablePredicates] using henc 4)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause05Witness] using hw 4)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow6_minimum_qubo_support (qs 5)
      (by simpa [fixedNimplyTablePredicates] using henc 5)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause06Witness] using hw 5)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow7_minimum_qubo_support (qs 6)
      (by simpa [fixedNimplyTablePredicates] using henc 6)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause07Witness] using hw 6)
  · simpa [fixedNimplyExpectedSupports] using fixedNimplyRow8_minimum_qubo_support (qs 7)
      (by simpa [fixedNimplyTablePredicates] using henc 7)
      (by simpa [fixedNimplyTablePredicates, olderSharedClause08Witness] using hw 7)

theorem fixed_nimply_uniform_support_lower_bound (qs : Fin 8 → Quadratic 4)
    (henc : ∀ i, Encodes (ternaryTableEnergy (qs i)) (ternaryTablePredicate (fixedNimplyTablePredicates i)))
    (hw : ∀ i a b c, fixedNimplyTablePredicates i a b c = true →
      (qs i).eval (ternaryAuxiliaryAssignment a b c (a && !b)) = 0) :
    48 ≤ ∑ i : Fin 8, quboSupportSize (qs i) := by
  calc
    48 = ∑ i : Fin 8, fixedNimplyExpectedSupports i := by decide
    _ ≤ ∑ i : Fin 8, quboSupportSize (qs i) :=
      Finset.sum_le_sum (fun i _ => fixed_nimply_profile_support_bounds qs henc hw i)

theorem fixed_nimply_printed_support_total :
    (∑ i : Fin 8, quboSupportSize (fixedNimplyPrintedQubos i)) = 48 := by decide

theorem fixed_nimply_printed_zero_coefficient_total :
    (∑ i : Fin 8, (10 - quboSupportSize (fixedNimplyPrintedQubos i))) = 32 := by decide
end CryptoQUBO
