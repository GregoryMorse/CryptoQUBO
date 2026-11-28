module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
public import CryptoQUBO.OlderRequiredTable14BinaryOptimality
public import CryptoQUBO.OlderRequiredTable21BinaryOptimality
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable01Binary0Zeros : Finset (Fin 16) := {0, 6, 10, 13}
def olderRequiredTable01Binary0False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 8), (1, 15)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable01Binary0Chunk0_check :
    olderRequiredTable01Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary0Zeros olderRequiredTable01Binary0False) = true := by decide
theorem olderRequiredTable01Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary0Zeros olderRequiredTable01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary0Zeros olderRequiredTable01Binary0False olderRequiredTable01Binary0Chunk0 olderRequiredTable01Binary0Chunk0_check
def olderRequiredTable01Binary0Certificates : List TableSupportCertificate := olderRequiredTable01Binary0Chunk0
theorem olderRequiredTable01Binary0_all_checked : ∀ c ∈ olderRequiredTable01Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary0Zeros olderRequiredTable01Binary0False := by
  exact olderRequiredTable01Binary0Chunk0_checked
theorem olderRequiredTable01Binary0_support_list_exact :
    olderRequiredTable01Binary0Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary0Certificates required233Support9List 9
    olderRequiredTable01Binary0_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary0Zeros olderRequiredTable01Binary0False
    olderRequiredTable01Binary0Certificates 9 (by decide) olderRequiredTable01Binary0_all_checked olderRequiredTable01Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary1Zeros : Finset (Fin 16) := {1, 7, 11, 12}
def olderRequiredTable01Binary1False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 9), (1, 14)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 9), (1, 15)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 5), (1, 9), (1, 14)], [(2, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable01Binary1Chunk0_check :
    olderRequiredTable01Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary1Zeros olderRequiredTable01Binary1False) = true := by decide
theorem olderRequiredTable01Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary1Zeros olderRequiredTable01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary1Zeros olderRequiredTable01Binary1False olderRequiredTable01Binary1Chunk0 olderRequiredTable01Binary1Chunk0_check
def olderRequiredTable01Binary1Certificates : List TableSupportCertificate := olderRequiredTable01Binary1Chunk0
theorem olderRequiredTable01Binary1_all_checked : ∀ c ∈ olderRequiredTable01Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary1Zeros olderRequiredTable01Binary1False := by
  exact olderRequiredTable01Binary1Chunk0_checked
theorem olderRequiredTable01Binary1_support_list_exact :
    olderRequiredTable01Binary1Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary1Certificates required233Support9List 9
    olderRequiredTable01Binary1_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary1Zeros olderRequiredTable01Binary1False
    olderRequiredTable01Binary1Certificates 9 (by decide) olderRequiredTable01Binary1_all_checked olderRequiredTable01Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary2Zeros : Finset (Fin 16) := {0, 6, 11, 12}
def olderRequiredTable01Binary2False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 8), (1, 15)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable01Binary2Chunk0_check :
    olderRequiredTable01Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary2Zeros olderRequiredTable01Binary2False) = true := by decide
theorem olderRequiredTable01Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary2Zeros olderRequiredTable01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary2Zeros olderRequiredTable01Binary2False olderRequiredTable01Binary2Chunk0 olderRequiredTable01Binary2Chunk0_check
def olderRequiredTable01Binary2Certificates : List TableSupportCertificate := olderRequiredTable01Binary2Chunk0
theorem olderRequiredTable01Binary2_all_checked : ∀ c ∈ olderRequiredTable01Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary2Zeros olderRequiredTable01Binary2False := by
  exact olderRequiredTable01Binary2Chunk0_checked
theorem olderRequiredTable01Binary2_support_list_exact :
    olderRequiredTable01Binary2Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary2Certificates required233Support9List 9
    olderRequiredTable01Binary2_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary2Zeros olderRequiredTable01Binary2False
    olderRequiredTable01Binary2Certificates 9 (by decide) olderRequiredTable01Binary2_all_checked olderRequiredTable01Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary3Zeros : Finset (Fin 16) := {1, 7, 10, 13}
def olderRequiredTable01Binary3False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 5), (1, 9), (1, 14)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 9), (1, 15)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (2, 5), (1, 9), (1, 14)], [(2, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable01Binary3Chunk0_check :
    olderRequiredTable01Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary3Zeros olderRequiredTable01Binary3False) = true := by decide
theorem olderRequiredTable01Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary3Zeros olderRequiredTable01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary3Zeros olderRequiredTable01Binary3False olderRequiredTable01Binary3Chunk0 olderRequiredTable01Binary3Chunk0_check
def olderRequiredTable01Binary3Certificates : List TableSupportCertificate := olderRequiredTable01Binary3Chunk0
theorem olderRequiredTable01Binary3_all_checked : ∀ c ∈ olderRequiredTable01Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary3Zeros olderRequiredTable01Binary3False := by
  exact olderRequiredTable01Binary3Chunk0_checked
theorem olderRequiredTable01Binary3_support_list_exact :
    olderRequiredTable01Binary3Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary3Certificates required233Support9List 9
    olderRequiredTable01Binary3_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary3Zeros olderRequiredTable01Binary3False
    olderRequiredTable01Binary3Certificates 9 (by decide) olderRequiredTable01Binary3_all_checked olderRequiredTable01Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary4Zeros : Finset (Fin 16) := {0, 7, 10, 12}
def olderRequiredTable01Binary4False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 8), (1, 15)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable01Binary4Chunk0_check :
    olderRequiredTable01Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary4Zeros olderRequiredTable01Binary4False) = true := by decide
theorem olderRequiredTable01Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary4Zeros olderRequiredTable01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary4Zeros olderRequiredTable01Binary4False olderRequiredTable01Binary4Chunk0 olderRequiredTable01Binary4Chunk0_check
def olderRequiredTable01Binary4Certificates : List TableSupportCertificate := olderRequiredTable01Binary4Chunk0
theorem olderRequiredTable01Binary4_all_checked : ∀ c ∈ olderRequiredTable01Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary4Zeros olderRequiredTable01Binary4False := by
  exact olderRequiredTable01Binary4Chunk0_checked
theorem olderRequiredTable01Binary4_support_list_exact :
    olderRequiredTable01Binary4Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary4Certificates required233Support9List 9
    olderRequiredTable01Binary4_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary4Zeros olderRequiredTable01Binary4False
    olderRequiredTable01Binary4Certificates 9 (by decide) olderRequiredTable01Binary4_all_checked olderRequiredTable01Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary5Zeros : Finset (Fin 16) := {1, 6, 11, 13}
def olderRequiredTable01Binary5False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 4), (1, 9), (1, 15)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 5), (1, 9), (1, 15)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 9), (1, 14)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 9), (1, 15)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (2, 9), (1, 14)], [(2, 1), (1, 6), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable01Binary5Chunk0_check :
    olderRequiredTable01Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary5Zeros olderRequiredTable01Binary5False) = true := by decide
theorem olderRequiredTable01Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary5Zeros olderRequiredTable01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary5Zeros olderRequiredTable01Binary5False olderRequiredTable01Binary5Chunk0 olderRequiredTable01Binary5Chunk0_check
def olderRequiredTable01Binary5Certificates : List TableSupportCertificate := olderRequiredTable01Binary5Chunk0
theorem olderRequiredTable01Binary5_all_checked : ∀ c ∈ olderRequiredTable01Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary5Zeros olderRequiredTable01Binary5False := by
  exact olderRequiredTable01Binary5Chunk0_checked
theorem olderRequiredTable01Binary5_support_list_exact :
    olderRequiredTable01Binary5Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary5Certificates required233Support9List 9
    olderRequiredTable01Binary5_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary5Zeros olderRequiredTable01Binary5False
    olderRequiredTable01Binary5Certificates 9 (by decide) olderRequiredTable01Binary5_all_checked olderRequiredTable01Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary6Zeros : Finset (Fin 16) := {1, 6, 10, 12}
def olderRequiredTable01Binary6False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable01Binary6Chunk0_check :
    olderRequiredTable01Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary6Zeros olderRequiredTable01Binary6False) = true := by decide
theorem olderRequiredTable01Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary6Zeros olderRequiredTable01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary6Zeros olderRequiredTable01Binary6False olderRequiredTable01Binary6Chunk0 olderRequiredTable01Binary6Chunk0_check
def olderRequiredTable01Binary6Certificates : List TableSupportCertificate := olderRequiredTable01Binary6Chunk0
theorem olderRequiredTable01Binary6_all_checked : ∀ c ∈ olderRequiredTable01Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary6Zeros olderRequiredTable01Binary6False := by
  exact olderRequiredTable01Binary6Chunk0_checked
theorem olderRequiredTable01Binary6_support_list_exact :
    olderRequiredTable01Binary6Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary6Certificates required233Support9List 9
    olderRequiredTable01Binary6_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary6Zeros olderRequiredTable01Binary6False
    olderRequiredTable01Binary6Certificates 9 (by decide) olderRequiredTable01Binary6_all_checked olderRequiredTable01Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable01Binary7Zeros : Finset (Fin 16) := {0, 7, 11, 13}
def olderRequiredTable01Binary7False : Finset (Fin 16) := {2, 3, 4, 5, 8, 9, 14, 15}
def olderRequiredTable01Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable01Binary7Chunk0_check :
    olderRequiredTable01Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable01Binary7Zeros olderRequiredTable01Binary7False) = true := by decide
theorem olderRequiredTable01Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable01Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable01Binary7Zeros olderRequiredTable01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable01Binary7Zeros olderRequiredTable01Binary7False olderRequiredTable01Binary7Chunk0 olderRequiredTable01Binary7Chunk0_check
def olderRequiredTable01Binary7Certificates : List TableSupportCertificate := olderRequiredTable01Binary7Chunk0
theorem olderRequiredTable01Binary7_all_checked : ∀ c ∈ olderRequiredTable01Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable01Binary7Zeros olderRequiredTable01Binary7False := by
  exact olderRequiredTable01Binary7Chunk0_checked
theorem olderRequiredTable01Binary7_support_list_exact :
    olderRequiredTable01Binary7Certificates.map TableSupportCertificate.support = required233Support9List := by rfl
theorem olderRequiredTable01Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 9 → ∃ c ∈ olderRequiredTable01Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable01Binary7Certificates required233Support9List 9
    olderRequiredTable01Binary7_support_list_exact required233_support9_coverage_check
theorem olderRequiredTable01Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    10 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable01Binary7Zeros olderRequiredTable01Binary7False
    olderRequiredTable01Binary7Certificates 9 (by decide) olderRequiredTable01Binary7_all_checked olderRequiredTable01Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable01Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    10 ≤ quboSupportSize q := by
  have h := olderRequiredTable01Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable01_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    10 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable01Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable01Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable01Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he8 he9 he14 he15 hz0 hz6 hz10 hz13
  omega
theorem olderRequiredTable01Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary0_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 9| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he8 he15 hz0 hz6 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable01Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 33 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he9 he14 he15 hz1 hz7 hz11 hz12
  omega
theorem olderRequiredTable01Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary1_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 2| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz7 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable01Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he8 he9 he14 he15 hz0 hz6 hz11 hz12
  omega
theorem olderRequiredTable01Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 8| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he8 he15 hz0 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable01Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 33 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he8 he9 he14 he15 hz1 hz7 hz10 hz13
  omega
theorem olderRequiredTable01Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 1| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable01Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he14 he15 hz0 hz7 hz10 hz12
  omega
theorem olderRequiredTable01Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary4_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 6| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he8 he15 hz0 hz7 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable01Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 33 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he9 he14 he15 hz1 hz6 hz11 hz13
  omega
theorem olderRequiredTable01Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 0| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable01Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 31 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he9 he14 hz1 hz6 hz10 hz12
  omega
theorem olderRequiredTable01Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary6_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 6| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable01Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he9 he14 hz1 hz6 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable01Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he9 he15 hz0 hz7 hz11 hz13
  omega
theorem olderRequiredTable01Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable01Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable01Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable01Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 8| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable01Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he9 he15 hz0 hz7 hz11 hz13
  have ha : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  omega
theorem olderRequiredTable01Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary0Zeros] at hi
      · simp [olderRequiredTable01Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simp [olderRequiredTable01Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
      · simp [olderRequiredTable01Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simp [olderRequiredTable01Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
      · simp [olderRequiredTable01Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simp [olderRequiredTable01Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary3Zeros] at hi
      · simp [olderRequiredTable01Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simp [olderRequiredTable01Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
      · simp [olderRequiredTable01Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simp [olderRequiredTable01Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary5Zeros] at hi
      · simp [olderRequiredTable01Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simp [olderRequiredTable01Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
      · simp [olderRequiredTable01Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simp [olderRequiredTable01Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable01Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable01Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable01Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable01Binary7Zeros] at hi
      · simp [olderRequiredTable01Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc false true false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true false false true (by decide)
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simp [olderRequiredTable01Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable01Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable01_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    25 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable01Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable01Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable01_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate))
    (hw : ∀ a b c, olderRequiredTable01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable01Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable01Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable01SelectedWitness (a b c : Bool) : Bool := olderRequiredTable01Witness a b c
def olderRequiredTable01SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable01Literal a b c s
def olderRequiredTable01SelectedTerms : List (QTerm 4) := olderRequiredTable01Terms
def olderRequiredTable01SelectedQubo : Quadratic 4 := olderRequiredTable01Qubo
theorem olderRequiredTable01Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable01SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable01SelectedLiteral a b c s := by
  exact olderRequiredTable01_literal_correct a b c s
theorem olderRequiredTable01Selected_literal_certificate : TernaryTableCertificate olderRequiredTable01SelectedLiteral olderRequiredTable01Predicate olderRequiredTable01SelectedWitness := olderRequiredTable01_literal_certificate
theorem olderRequiredTable01Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable01SelectedLiteral olderRequiredTable01Predicate olderRequiredTable01SelectedWitness := olderRequiredTable01_unit_cost_certificate
theorem olderRequiredTable01Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable01SelectedQubo)
    (fun x => if olderRequiredTable01Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable01Selected_literal_correct olderRequiredTable01Selected_unit_cost_certificate
theorem olderRequiredTable01Selected_metrics : quboSupportSize olderRequiredTable01SelectedQubo = 10 ∧ quboCoefficientBound olderRequiredTable01SelectedQubo = 4 ∧
    olderRequiredTable01SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable01SelectedQubo (tableNonconstantIndex i)) = 25 := by decide
theorem olderRequiredTable01_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable01Qubo (tableNonconstantIndex i)) = 25 := by decide
theorem olderRequiredTable01_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable01Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable01Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable01Literal olderRequiredTable01Predicate olderRequiredTable01Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable01Qubo) (fun x => if olderRequiredTable01Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable01Qubo = 10 ∧ quboCoefficientBound olderRequiredTable01Qubo = 4 ∧ olderRequiredTable01Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable01Qubo (tableNonconstantIndex i)) = 25 ∧
    ternaryMinimumOneAuxiliary 105 ∧
    (∀ a b c s, olderRequiredTable01SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable01SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable01SelectedLiteral olderRequiredTable01Predicate olderRequiredTable01SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable01SelectedQubo) (fun x => if olderRequiredTable01Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable01SelectedQubo = 10 ∧ quboCoefficientBound olderRequiredTable01SelectedQubo = 4 ∧ olderRequiredTable01SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable01SelectedQubo (tableNonconstantIndex i)) = 25 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable01Predicate) →
      (∀ a b c, olderRequiredTable01Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable01Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable01SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable01SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable01SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable01_literal_correct, olderRequiredTable01_literal_certificate, olderRequiredTable01_realizes_unit_cost, olderRequiredTable01_coefficient_metrics.1,
    olderRequiredTable01_coefficient_metrics.2.1, olderRequiredTable01_coefficient_metrics.2.2, olderRequiredTable01_printed_L1, olderRequiredTable01_minimum_one_auxiliary,
    olderRequiredTable01Selected_literal_correct, olderRequiredTable01Selected_literal_certificate, olderRequiredTable01Selected_realizes_unit_cost,
    olderRequiredTable01Selected_metrics.1, olderRequiredTable01Selected_metrics.2.1, olderRequiredTable01Selected_metrics.2.2.1, olderRequiredTable01Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable01_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable01_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable01_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable01_coefficient_metrics.1, olderRequiredTable01Selected_metrics.1, olderRequiredTable01Selected_metrics.2.1, olderRequiredTable01Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
