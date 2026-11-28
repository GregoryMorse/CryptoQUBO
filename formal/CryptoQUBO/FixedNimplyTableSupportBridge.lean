module
public import CryptoQUBO.FixedNimplyTableSupport
public import CryptoQUBO.OlderSharedClauses
public import Mathlib.Tactic.FinCases
public import Mathlib.Algebra.BigOperators.Fin
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO
open scoped BigOperators
def fixedTableAssignment : Fin 16 → Assignment 4 := ![ternaryAuxiliaryAssignment false false false false, ternaryAuxiliaryAssignment false false false true, ternaryAuxiliaryAssignment false false true false, ternaryAuxiliaryAssignment false false true true, ternaryAuxiliaryAssignment false true false false, ternaryAuxiliaryAssignment false true false true, ternaryAuxiliaryAssignment false true true false, ternaryAuxiliaryAssignment false true true true, ternaryAuxiliaryAssignment true false false false, ternaryAuxiliaryAssignment true false false true, ternaryAuxiliaryAssignment true false true false, ternaryAuxiliaryAssignment true false true true, ternaryAuxiliaryAssignment true true false false, ternaryAuxiliaryAssignment true true false true, ternaryAuxiliaryAssignment true true true false, ternaryAuxiliaryAssignment true true true true]
def fixedTableQuadraticVector (q : Quadratic 4) : TableCoefficients :=
  ![q.linear 0, q.linear 1, q.linear 2, q.linear 3, q.pair 0 1, q.pair 0 2,
    q.pair 0 3, q.pair 1 2, q.pair 1 3, q.pair 2 3, q.constant]
theorem fixed_table_vector_eval (q : Quadratic 4) (i : Fin 16) :
    tableVectorEnergy fixedNimplyFeatures (fixedTableQuadraticVector q) i =
      q.eval (fixedTableAssignment i) := by
  fin_cases i <;> simp [tableVectorEnergy, fixedNimplyFeatures, fixedTableQuadraticVector,
    fixedTableAssignment, Quadratic.eval, ternaryAuxiliaryAssignment, bit,
    List.ofFn_succ, List.ofFn_zero, Fin.sum_univ_succ] <;> omega
theorem fixed_table_vector_support_card (q : Quadratic 4) :
    (tableVectorSupport (fixedTableQuadraticVector q)).card = quboSupportSize q := by
  let indices := List.finRange 10
  have hnd : indices.Nodup := by decide
  have hu : indices.toFinset = (Finset.univ : Finset (Fin 10)) := by decide
  have hcoeff : quboNonconstantCoefficients q =
      indices.map (fun i => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
    simp [indices, List.finRange, quboNonconstantCoefficients, fixedTableQuadraticVector,
      tableNonconstantIndex, List.ofFn_succ, List.ofFn_zero]
  have hc := hnd.card_eq_countP
    (P := fun i => fixedTableQuadraticVector q (tableNonconstantIndex i) ≠ 0)
  rw [hu] at hc
  change (Finset.univ.filter (fun i => fixedTableQuadraticVector q (tableNonconstantIndex i) ≠ 0)).card = _
  rw [hc, quboSupportSize, ← List.countP_eq_length_filter, hcoeff, List.countP_map]
  apply List.countP_congr
  intro i _
  simp
theorem fixed_table_false_positive (q : Quadratic 4) (P : Bool → Bool → Bool → Bool)
    (h : Encodes (ternaryTableEnergy q) (ternaryTablePredicate P))
    (a b c s : Bool) (hp : P a b c ≠ true) :
    0 < q.eval (ternaryAuxiliaryAssignment a b c s) := by
  have hn := h.nonnegative (a, b, c) s
  have hne : q.eval (ternaryAuxiliaryAssignment a b c s) ≠ 0 := by
    intro hz
    exact hp ((h.zero_iff (a, b, c)).mp ⟨s, hz⟩)
  change 0 ≤ q.eval (ternaryAuxiliaryAssignment a b c s) at hn
  omega

theorem fixedNimplyRow1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause01Predicate))
    (hw : ∀ a b c, olderSharedClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause01Witness a b c)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := fixedNimplyRow1_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow1Zeros] at hi
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause01Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause01Predicate henc false false false true (by decide)
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
      · simp [fixedNimplyRow1False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause02Predicate))
    (hw : ∀ a b c, olderSharedClause02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause02Witness a b c)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := fixedNimplyRow2_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
      · simp [fixedNimplyRow2Zeros] at hi
      · simp [fixedNimplyRow2Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
      · simp [fixedNimplyRow2Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause02Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause02Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause02Predicate henc false false true true (by decide)
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
      · simp [fixedNimplyRow2False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause03Predicate))
    (hw : ∀ a b c, olderSharedClause03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause03Witness a b c)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := fixedNimplyRow3_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
      · simp [fixedNimplyRow3Zeros] at hi
      · simp [fixedNimplyRow3Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
      · simp [fixedNimplyRow3Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause03Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause03Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause03Predicate henc false true false true (by decide)
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
      · simp [fixedNimplyRow3False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause04Predicate))
    (hw : ∀ a b c, olderSharedClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause04Witness a b c)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := fixedNimplyRow4_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
      · simp [fixedNimplyRow4Zeros] at hi
      · simp [fixedNimplyRow4Zeros] at hi
      · simp [fixedNimplyRow4Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause04Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause04Predicate henc true false false true (by decide)
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
      · simp [fixedNimplyRow4False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause05Predicate))
    (hw : ∀ a b c, olderSharedClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause05Witness a b c)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := fixedNimplyRow5_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
      · simp [fixedNimplyRow5Zeros] at hi
      · simp [fixedNimplyRow5Zeros] at hi
      · simp [fixedNimplyRow5Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause05Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause05Predicate henc false true true true (by decide)
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
      · simp [fixedNimplyRow5False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause06Predicate))
    (hw : ∀ a b c, olderSharedClause06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause06Witness a b c)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := fixedNimplyRow6_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause06Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause06Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause06Predicate henc true false true true (by decide)
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
      · simp [fixedNimplyRow6False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause07Predicate))
    (hw : ∀ a b c, olderSharedClause07Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause07Witness a b c)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := fixedNimplyRow7_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw true false true (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
      · simp [fixedNimplyRow7Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause07Witness] using hw true true true (by decide)
      · simp [fixedNimplyRow7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause07Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause07Predicate henc true true false true (by decide)
      · simp [fixedNimplyRow7False] at hi
      · simp [fixedNimplyRow7False] at hi
    )
  rwa [fixed_table_vector_support_card] at h

theorem fixedNimplyRow8_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderSharedClause08Predicate))
    (hw : ∀ a b c, olderSharedClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause08Witness a b c)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := fixedNimplyRow8_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw false false false (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw false false true (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw false true false (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw false true true (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simp [fixedNimplyRow8Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw true false false (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, olderSharedClause08Witness] using hw true true false (by decide)
      · simp [fixedNimplyRow8Zeros] at hi
      · simp [fixedNimplyRow8Zeros] at hi
      · simp [fixedNimplyRow8Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simp [fixedNimplyRow8False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderSharedClause08Predicate henc true true true true (by decide)
    )
  rwa [fixed_table_vector_support_card] at h

end CryptoQUBO
