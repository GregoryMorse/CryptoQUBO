module
public import CryptoQUBO.OlderRequiredTable14BinaryOptimality
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators

-- Swap a,b, preserving the source's chosen pair and every meaningful coefficient.
-- Unused diagonal/lower-triangular slots are normalized to zero; constant is exact.
def required159SwapAB (q : Quadratic 4) : Quadratic 4 where
  constant := q.constant
  linear := ![q.linear 1, q.linear 0, q.linear 2, q.linear 3]
  pair := ![![0, q.pair 0 1, q.pair 1 2, q.pair 1 3],
    ![0, 0, q.pair 0 2, q.pair 0 3], ![0, 0, 0, q.pair 2 3], ![0, 0, 0, 0]]

theorem required159SwapAB_eval (q : Quadratic 4) (a b c s : Bool) :
    (required159SwapAB q).eval (ternaryAuxiliaryAssignment a b c s) =
      q.eval (ternaryAuxiliaryAssignment b a c s) := by
  cases a <;> cases b <;> cases c <;> cases s <;>
    simp [required159SwapAB, Quadratic.eval, ternaryAuxiliaryAssignment, bit,
      List.ofFn_succ, List.ofFn_zero] <;> omega

theorem required159SwapAB_coefficients (q : Quadratic 4) :
    (quboNonconstantCoefficients (required159SwapAB q)).Perm (quboNonconstantCoefficients q) := by
  rw [List.perm_iff_count]
  intro z
  simp [quboNonconstantCoefficients, required159SwapAB, List.ofFn_succ, List.ofFn_zero]
  simp only [List.count_cons, List.count_nil]
  omega

theorem required159SwapAB_support (q : Quadratic 4) :
    quboSupportSize (required159SwapAB q) = quboSupportSize q := by
  exact ((required159SwapAB_coefficients q).filter (fun v => v != 0)).length_eq

theorem required159SwapAB_magnitude (q : Quadratic 4) :
    quboCoefficientBound (required159SwapAB q) = quboCoefficientBound q := by
  unfold quboCoefficientBound
  apply (required159SwapAB_coefficients q).foldl_eq'
  intro x hx y hy z
  exact (max_assoc z x.natAbs y.natAbs).trans
    ((congrArg (max z) (max_comm x.natAbs y.natAbs)).trans
      (max_assoc z y.natAbs x.natAbs).symm)

theorem required159SwapAB_L1 (q : Quadratic 4) :
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector (required159SwapAB q) (tableNonconstantIndex i)) =
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  simp [olderSynthesisL1, fixedTableQuadraticVector, tableNonconstantIndex,
    required159SwapAB, Fin.sum_univ_succ]
  omega

theorem required159_predicate_swap (a b c : Bool) :
    olderRequiredTable14Predicate a b c = olderRequiredTable12Predicate b a c := by
  cases a <;> cases b <;> cases c <;> decide

theorem required159_binary_witness_swap (fa fb fs a b : Bool) :
    ternaryBinaryWitness fb fa fs a b = ternaryBinaryWitness fa fb fs b a := by
  cases fa <;> cases fb <;> cases fs <;> cases a <;> cases b <;> decide

theorem required159SwapAB_encodes (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable12Predicate)) :
    Encodes (ternaryTableEnergy (required159SwapAB q)) (ternaryTablePredicate olderRequiredTable14Predicate) := by
  constructor
  · intro x s
    simpa only [ternaryTableEnergy, required159SwapAB_eval] using henc.nonnegative (x.2.1,x.1,x.2.2) s
  · intro x
    simpa only [ternaryTableEnergy, required159SwapAB_eval, ternaryTablePredicate, required159_predicate_swap] using henc.zero_iff (x.2.1,x.1,x.2.2)

theorem required159SwapAB_witness (fa fb fs : Bool) (q : Quadratic 4)
    (hw : ∀ a b c, olderRequiredTable12Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    ∀ a b c, olderRequiredTable14Predicate a b c = true →
      (required159SwapAB q).eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fb fa fs a b)) = 0 := by
  intro a b c h
  rw [required159SwapAB_eval, required159_binary_witness_swap]
  exact hw b a c ((required159_predicate_swap a b c) ▸ h)

theorem olderRequiredTable12_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable12Predicate))
    (hw : ∀ a b c, olderRequiredTable12Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14_source_binary_support_lower_bound fb fa fs (required159SwapAB q)
    (required159SwapAB_encodes q henc) (required159SwapAB_witness fa fb fs q hw)
  simpa only [required159SwapAB_support] using h

theorem olderRequiredTable12_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable12Predicate))
    (hw : ∀ a b c, olderRequiredTable12Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14_source_binary_magnitude_lower_bound fb fa fs (required159SwapAB q)
    (required159SwapAB_encodes q henc) (required159SwapAB_witness fa fb fs q hw)
  simpa only [required159SwapAB_magnitude] using h

theorem olderRequiredTable12_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable12Predicate))
    (hw : ∀ a b c, olderRequiredTable12Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14_source_binary_L1_lower_bound fb fa fs (required159SwapAB q)
    (required159SwapAB_encodes q henc) (required159SwapAB_witness fa fb fs q hw)
  simpa only [required159SwapAB_L1] using h
def olderRequiredTable12SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness false true false a b
def olderRequiredTable12SelectedLiteral (a b c s : Bool) : Int := 2 * bit a - bit a * bit b - bit a * bit c - 2 * bit a * bit s + 2 * bit b * bit s + 2 * bit c * bit s
def olderRequiredTable12SelectedTerms : List (QTerm 4) := [.linear 2 0, .product (-1) 0 1, .product (-1) 0 2, .product (-2) 0 3, .product 2 1 3, .product 2 2 3]
def olderRequiredTable12SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable12SelectedTerms
theorem olderRequiredTable12Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable12SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable12SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable12Selected_literal_certificate : TernaryTableCertificate olderRequiredTable12SelectedLiteral olderRequiredTable12Predicate olderRequiredTable12SelectedWitness := by decide
theorem olderRequiredTable12Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable12SelectedLiteral olderRequiredTable12Predicate olderRequiredTable12SelectedWitness := by decide
theorem olderRequiredTable12Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable12SelectedQubo)
    (fun x => if olderRequiredTable12Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable12Selected_literal_correct olderRequiredTable12Selected_unit_cost_certificate
theorem olderRequiredTable12Selected_metrics : quboSupportSize olderRequiredTable12SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable12SelectedQubo = 2 ∧
    olderRequiredTable12SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable12SelectedQubo (tableNonconstantIndex i)) = 10 := by decide
theorem olderRequiredTable12_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable12Qubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable12_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable12Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable12Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable12Literal olderRequiredTable12Predicate olderRequiredTable12Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable12Qubo) (fun x => if olderRequiredTable12Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable12Qubo = 6 ∧ quboCoefficientBound olderRequiredTable12Qubo = 4 ∧ olderRequiredTable12Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable12Qubo (tableNonconstantIndex i)) = 12 ∧
    ternaryMinimumOneAuxiliary 159 ∧
    (∀ a b c s, olderRequiredTable12SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable12SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable12SelectedLiteral olderRequiredTable12Predicate olderRequiredTable12SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable12SelectedQubo) (fun x => if olderRequiredTable12Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable12SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable12SelectedQubo = 2 ∧ olderRequiredTable12SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable12SelectedQubo (tableNonconstantIndex i)) = 10 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable12Predicate) →
      (∀ a b c, olderRequiredTable12Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable12Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable12SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable12SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable12SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable12_literal_correct, olderRequiredTable12_literal_certificate, olderRequiredTable12_realizes_unit_cost, olderRequiredTable12_coefficient_metrics.1,
    olderRequiredTable12_coefficient_metrics.2.1, olderRequiredTable12_coefficient_metrics.2.2, olderRequiredTable12_printed_L1, olderRequiredTable12_minimum_one_auxiliary,
    olderRequiredTable12Selected_literal_correct, olderRequiredTable12Selected_literal_certificate, olderRequiredTable12Selected_realizes_unit_cost,
    olderRequiredTable12Selected_metrics.1, olderRequiredTable12Selected_metrics.2.1, olderRequiredTable12Selected_metrics.2.2.1, olderRequiredTable12Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable12_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable12_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable12_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable12_coefficient_metrics.1, olderRequiredTable12Selected_metrics.1, olderRequiredTable12Selected_metrics.2.1, olderRequiredTable12Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
