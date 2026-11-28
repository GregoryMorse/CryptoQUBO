module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
public import CryptoQUBO.OlderRequiredTable14BinaryOptimality
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
def required107Support8List : List (Finset (Fin 10)) := [
  {0, 1, 2, 3, 4, 5, 6, 7},
  {0, 1, 2, 3, 4, 5, 6, 8},
  {0, 1, 2, 3, 4, 5, 6, 9},
  {0, 1, 2, 3, 4, 5, 7, 8},
  {0, 1, 2, 3, 4, 5, 7, 9},
  {0, 1, 2, 3, 4, 5, 8, 9},
  {0, 1, 2, 3, 4, 6, 7, 8},
  {0, 1, 2, 3, 4, 6, 7, 9},
  {0, 1, 2, 3, 4, 6, 8, 9},
  {0, 1, 2, 3, 4, 7, 8, 9},
  {0, 1, 2, 3, 5, 6, 7, 8},
  {0, 1, 2, 3, 5, 6, 7, 9},
  {0, 1, 2, 3, 5, 6, 8, 9},
  {0, 1, 2, 3, 5, 7, 8, 9},
  {0, 1, 2, 3, 6, 7, 8, 9},
  {0, 1, 2, 4, 5, 6, 7, 8},
  {0, 1, 2, 4, 5, 6, 7, 9},
  {0, 1, 2, 4, 5, 6, 8, 9},
  {0, 1, 2, 4, 5, 7, 8, 9},
  {0, 1, 2, 4, 6, 7, 8, 9},
  {0, 1, 2, 5, 6, 7, 8, 9},
  {0, 1, 3, 4, 5, 6, 7, 8},
  {0, 1, 3, 4, 5, 6, 7, 9},
  {0, 1, 3, 4, 5, 6, 8, 9},
  {0, 1, 3, 4, 5, 7, 8, 9},
  {0, 1, 3, 4, 6, 7, 8, 9},
  {0, 1, 3, 5, 6, 7, 8, 9},
  {0, 1, 4, 5, 6, 7, 8, 9},
  {0, 2, 3, 4, 5, 6, 7, 8},
  {0, 2, 3, 4, 5, 6, 7, 9},
  {0, 2, 3, 4, 5, 6, 8, 9},
  {0, 2, 3, 4, 5, 7, 8, 9},
  {0, 2, 3, 4, 6, 7, 8, 9},
  {0, 2, 3, 5, 6, 7, 8, 9},
  {0, 2, 4, 5, 6, 7, 8, 9},
  {0, 3, 4, 5, 6, 7, 8, 9},
  {1, 2, 3, 4, 5, 6, 7, 8},
  {1, 2, 3, 4, 5, 6, 7, 9},
  {1, 2, 3, 4, 5, 6, 8, 9},
  {1, 2, 3, 4, 5, 7, 8, 9},
  {1, 2, 3, 4, 6, 7, 8, 9},
  {1, 2, 3, 5, 6, 7, 8, 9},
  {1, 2, 4, 5, 6, 7, 8, 9},
  {1, 3, 4, 5, 6, 7, 8, 9},
  {2, 3, 4, 5, 6, 7, 8, 9}
]
theorem required107_support8_coverage_check : tableSupportListCoverageCheck required107Support8List 8 = true := by decide
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable02Binary0Zeros : Finset (Fin 16) := {0, 2, 6, 10, 13}
def olderRequiredTable02Binary0False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 15)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable02Binary0Chunk0_check :
    olderRequiredTable02Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False) = true := by decide
theorem olderRequiredTable02Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False olderRequiredTable02Binary0Chunk0 olderRequiredTable02Binary0Chunk0_check
def olderRequiredTable02Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable02Binary0Chunk1_check :
    olderRequiredTable02Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False) = true := by decide
theorem olderRequiredTable02Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False olderRequiredTable02Binary0Chunk1 olderRequiredTable02Binary0Chunk1_check
def olderRequiredTable02Binary0Certificates : List TableSupportCertificate := olderRequiredTable02Binary0Chunk0 ++ (olderRequiredTable02Binary0Chunk1)
theorem olderRequiredTable02Binary0_all_checked : ∀ c ∈ olderRequiredTable02Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False := by
  intro c hc
  simp only [olderRequiredTable02Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary0Chunk0_checked c h0
  · exact olderRequiredTable02Binary0Chunk1_checked c h1
theorem olderRequiredTable02Binary0_support_list_exact :
    olderRequiredTable02Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary0Certificates required107Support8List 8
    olderRequiredTable02Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary0Zeros olderRequiredTable02Binary0False
    olderRequiredTable02Binary0Certificates 8 (by decide) olderRequiredTable02Binary0_all_checked olderRequiredTable02Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary1Zeros : Finset (Fin 16) := {1, 3, 7, 11, 12}
def olderRequiredTable02Binary1False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable02Binary1Chunk0_check :
    olderRequiredTable02Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False) = true := by decide
theorem olderRequiredTable02Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False olderRequiredTable02Binary1Chunk0 olderRequiredTable02Binary1Chunk0_check
def olderRequiredTable02Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable02Binary1Chunk1_check :
    olderRequiredTable02Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False) = true := by decide
theorem olderRequiredTable02Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False olderRequiredTable02Binary1Chunk1 olderRequiredTable02Binary1Chunk1_check
def olderRequiredTable02Binary1Certificates : List TableSupportCertificate := olderRequiredTable02Binary1Chunk0 ++ (olderRequiredTable02Binary1Chunk1)
theorem olderRequiredTable02Binary1_all_checked : ∀ c ∈ olderRequiredTable02Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False := by
  intro c hc
  simp only [olderRequiredTable02Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary1Chunk0_checked c h0
  · exact olderRequiredTable02Binary1Chunk1_checked c h1
theorem olderRequiredTable02Binary1_support_list_exact :
    olderRequiredTable02Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary1Certificates required107Support8List 8
    olderRequiredTable02Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary1Zeros olderRequiredTable02Binary1False
    olderRequiredTable02Binary1Certificates 8 (by decide) olderRequiredTable02Binary1_all_checked olderRequiredTable02Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary2Zeros : Finset (Fin 16) := {0, 2, 6, 11, 12}
def olderRequiredTable02Binary2False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 4), (1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable02Binary2Chunk0_check :
    olderRequiredTable02Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False) = true := by decide
theorem olderRequiredTable02Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False olderRequiredTable02Binary2Chunk0 olderRequiredTable02Binary2Chunk0_check
def olderRequiredTable02Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable02Binary2Chunk1_check :
    olderRequiredTable02Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False) = true := by decide
theorem olderRequiredTable02Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False olderRequiredTable02Binary2Chunk1 olderRequiredTable02Binary2Chunk1_check
def olderRequiredTable02Binary2Certificates : List TableSupportCertificate := olderRequiredTable02Binary2Chunk0 ++ (olderRequiredTable02Binary2Chunk1)
theorem olderRequiredTable02Binary2_all_checked : ∀ c ∈ olderRequiredTable02Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False := by
  intro c hc
  simp only [olderRequiredTable02Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary2Chunk0_checked c h0
  · exact olderRequiredTable02Binary2Chunk1_checked c h1
theorem olderRequiredTable02Binary2_support_list_exact :
    olderRequiredTable02Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary2Certificates required107Support8List 8
    olderRequiredTable02Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary2Zeros olderRequiredTable02Binary2False
    olderRequiredTable02Binary2Certificates 8 (by decide) olderRequiredTable02Binary2_all_checked olderRequiredTable02Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary3Zeros : Finset (Fin 16) := {1, 3, 7, 10, 13}
def olderRequiredTable02Binary3False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 3), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable02Binary3Chunk0_check :
    olderRequiredTable02Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False) = true := by decide
theorem olderRequiredTable02Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False olderRequiredTable02Binary3Chunk0 olderRequiredTable02Binary3Chunk0_check
def olderRequiredTable02Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(2, 5), (1, 9), (1, 14)], [(2, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(2, 5), (1, 9), (1, 14)], [(2, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(2, 5), (1, 9), (1, 14)], [(2, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(2, 5), (1, 9), (1, 14)], [(2, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable02Binary3Chunk1_check :
    olderRequiredTable02Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False) = true := by decide
theorem olderRequiredTable02Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False olderRequiredTable02Binary3Chunk1 olderRequiredTable02Binary3Chunk1_check
def olderRequiredTable02Binary3Certificates : List TableSupportCertificate := olderRequiredTable02Binary3Chunk0 ++ (olderRequiredTable02Binary3Chunk1)
theorem olderRequiredTable02Binary3_all_checked : ∀ c ∈ olderRequiredTable02Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False := by
  intro c hc
  simp only [olderRequiredTable02Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary3Chunk0_checked c h0
  · exact olderRequiredTable02Binary3Chunk1_checked c h1
theorem olderRequiredTable02Binary3_support_list_exact :
    olderRequiredTable02Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary3Certificates required107Support8List 8
    olderRequiredTable02Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary3Zeros olderRequiredTable02Binary3False
    olderRequiredTable02Binary3Certificates 8 (by decide) olderRequiredTable02Binary3_all_checked olderRequiredTable02Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary4Zeros : Finset (Fin 16) := {0, 2, 7, 10, 12}
def olderRequiredTable02Binary4False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 8), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable02Binary4Chunk0_check :
    olderRequiredTable02Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False) = true := by decide
theorem olderRequiredTable02Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False olderRequiredTable02Binary4Chunk0 olderRequiredTable02Binary4Chunk0_check
def olderRequiredTable02Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable02Binary4Chunk1_check :
    olderRequiredTable02Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False) = true := by decide
theorem olderRequiredTable02Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False olderRequiredTable02Binary4Chunk1 olderRequiredTable02Binary4Chunk1_check
def olderRequiredTable02Binary4Certificates : List TableSupportCertificate := olderRequiredTable02Binary4Chunk0 ++ (olderRequiredTable02Binary4Chunk1)
theorem olderRequiredTable02Binary4_all_checked : ∀ c ∈ olderRequiredTable02Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False := by
  intro c hc
  simp only [olderRequiredTable02Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary4Chunk0_checked c h0
  · exact olderRequiredTable02Binary4Chunk1_checked c h1
theorem olderRequiredTable02Binary4_support_list_exact :
    olderRequiredTable02Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary4Certificates required107Support8List 8
    olderRequiredTable02Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary4Zeros olderRequiredTable02Binary4False
    olderRequiredTable02Binary4Certificates 8 (by decide) olderRequiredTable02Binary4_all_checked olderRequiredTable02Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary5Zeros : Finset (Fin 16) := {1, 3, 6, 11, 13}
def olderRequiredTable02Binary5False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 9), (1, 15)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 4), (1, 9), (1, 15)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 9), (1, 15)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable02Binary5Chunk0_check :
    olderRequiredTable02Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False) = true := by decide
theorem olderRequiredTable02Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False olderRequiredTable02Binary5Chunk0 olderRequiredTable02Binary5Chunk0_check
def olderRequiredTable02Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9), (1, 15)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (2, 9), (1, 14)], [(2, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable02Binary5Chunk1_check :
    olderRequiredTable02Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False) = true := by decide
theorem olderRequiredTable02Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False olderRequiredTable02Binary5Chunk1 olderRequiredTable02Binary5Chunk1_check
def olderRequiredTable02Binary5Certificates : List TableSupportCertificate := olderRequiredTable02Binary5Chunk0 ++ (olderRequiredTable02Binary5Chunk1)
theorem olderRequiredTable02Binary5_all_checked : ∀ c ∈ olderRequiredTable02Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False := by
  intro c hc
  simp only [olderRequiredTable02Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary5Chunk0_checked c h0
  · exact olderRequiredTable02Binary5Chunk1_checked c h1
theorem olderRequiredTable02Binary5_support_list_exact :
    olderRequiredTable02Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary5Certificates required107Support8List 8
    olderRequiredTable02Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary5Zeros olderRequiredTable02Binary5False
    olderRequiredTable02Binary5Certificates 8 (by decide) olderRequiredTable02Binary5_all_checked olderRequiredTable02Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary6Zeros : Finset (Fin 16) := {1, 3, 6, 10, 12}
def olderRequiredTable02Binary6False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable02Binary6Chunk0_check :
    olderRequiredTable02Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False) = true := by decide
theorem olderRequiredTable02Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False olderRequiredTable02Binary6Chunk0 olderRequiredTable02Binary6Chunk0_check
def olderRequiredTable02Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable02Binary6Chunk1_check :
    olderRequiredTable02Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False) = true := by decide
theorem olderRequiredTable02Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False olderRequiredTable02Binary6Chunk1 olderRequiredTable02Binary6Chunk1_check
def olderRequiredTable02Binary6Certificates : List TableSupportCertificate := olderRequiredTable02Binary6Chunk0 ++ (olderRequiredTable02Binary6Chunk1)
theorem olderRequiredTable02Binary6_all_checked : ∀ c ∈ olderRequiredTable02Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False := by
  intro c hc
  simp only [olderRequiredTable02Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary6Chunk0_checked c h0
  · exact olderRequiredTable02Binary6Chunk1_checked c h1
theorem olderRequiredTable02Binary6_support_list_exact :
    olderRequiredTable02Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary6Certificates required107Support8List 8
    olderRequiredTable02Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary6Zeros olderRequiredTable02Binary6False
    olderRequiredTable02Binary6Certificates 8 (by decide) olderRequiredTable02Binary6_all_checked olderRequiredTable02Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable02Binary7Zeros : Finset (Fin 16) := {0, 2, 7, 11, 13}
def olderRequiredTable02Binary7False : Finset (Fin 16) := {4, 5, 8, 9, 14, 15}
def olderRequiredTable02Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable02Binary7Chunk0_check :
    olderRequiredTable02Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False) = true := by decide
theorem olderRequiredTable02Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable02Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False olderRequiredTable02Binary7Chunk0 olderRequiredTable02Binary7Chunk0_check
def olderRequiredTable02Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 8), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 9), (1, 15)], [(1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable02Binary7Chunk1_check :
    olderRequiredTable02Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False) = true := by decide
theorem olderRequiredTable02Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable02Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False olderRequiredTable02Binary7Chunk1 olderRequiredTable02Binary7Chunk1_check
def olderRequiredTable02Binary7Certificates : List TableSupportCertificate := olderRequiredTable02Binary7Chunk0 ++ (olderRequiredTable02Binary7Chunk1)
theorem olderRequiredTable02Binary7_all_checked : ∀ c ∈ olderRequiredTable02Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False := by
  intro c hc
  simp only [olderRequiredTable02Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable02Binary7Chunk0_checked c h0
  · exact olderRequiredTable02Binary7Chunk1_checked c h1
theorem olderRequiredTable02Binary7_support_list_exact :
    olderRequiredTable02Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable02Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable02Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable02Binary7Certificates required107Support8List 8
    olderRequiredTable02Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable02Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable02Binary7Zeros olderRequiredTable02Binary7False
    olderRequiredTable02Binary7Certificates 8 (by decide) olderRequiredTable02Binary7_all_checked olderRequiredTable02Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable02Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable02Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable02_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable02Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable02Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable02Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he8 he9 he14 he15 hz0 hz2 hz6 hz10 hz13
  omega
theorem olderRequiredTable02Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz0 hz2 hz6 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable02Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 22 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he8 he9 he14 he15 hz1 hz3 hz7 hz11 hz12
  omega
theorem olderRequiredTable02Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz1 hz3 hz7 hz11 hz12
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable02Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he8 he9 he14 he15 hz0 hz2 hz6 hz11 hz12
  omega
theorem olderRequiredTable02Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz0 hz2 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable02Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he9 he14 he15 hz1 hz3 hz7 hz10 hz13
  omega
theorem olderRequiredTable02Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 1| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable02Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he14 he15 hz0 hz2 hz7 hz10 hz12
  omega
theorem olderRequiredTable02Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz0 hz2 hz7 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable02Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he9 he14 he15 hz1 hz3 hz6 hz11 hz13
  omega
theorem olderRequiredTable02Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 0| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable02Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 24 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he8 he9 he14 hz1 hz3 hz6 hz10 hz12
  omega
theorem olderRequiredTable02Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 2| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable02Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he14 hz6 hz10 hz12
  have ha : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  omega
theorem olderRequiredTable02Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he9 he15 hz0 hz2 hz7 hz11 hz13
  omega
theorem olderRequiredTable02Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable02Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable02Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable02Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable02Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he15 hz0 hz2 hz7 hz11 hz13
  have ha : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  omega
theorem olderRequiredTable02Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary0Zeros] at hi
      · simp [olderRequiredTable02Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simp [olderRequiredTable02Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
      · simp [olderRequiredTable02Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simp [olderRequiredTable02Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
      · simp [olderRequiredTable02Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simp [olderRequiredTable02Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary3Zeros] at hi
      · simp [olderRequiredTable02Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simp [olderRequiredTable02Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
      · simp [olderRequiredTable02Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simp [olderRequiredTable02Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary5Zeros] at hi
      · simp [olderRequiredTable02Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simp [olderRequiredTable02Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
      · simp [olderRequiredTable02Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simp [olderRequiredTable02Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable02Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable02Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable02Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable02Binary7Zeros] at hi
      · simp [olderRequiredTable02Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc false true false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true false false true (by decide)
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simp [olderRequiredTable02Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable02Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable02_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable02Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable02Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable02_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate))
    (hw : ∀ a b c, olderRequiredTable02Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable02Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable02Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable02SelectedWitness (a b c : Bool) : Bool := olderRequiredTable02Witness a b c
def olderRequiredTable02SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable02Literal a b c s
def olderRequiredTable02SelectedTerms : List (QTerm 4) := olderRequiredTable02Terms
def olderRequiredTable02SelectedQubo : Quadratic 4 := olderRequiredTable02Qubo
theorem olderRequiredTable02Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable02SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable02SelectedLiteral a b c s := by
  exact olderRequiredTable02_literal_correct a b c s
theorem olderRequiredTable02Selected_literal_certificate : TernaryTableCertificate olderRequiredTable02SelectedLiteral olderRequiredTable02Predicate olderRequiredTable02SelectedWitness := olderRequiredTable02_literal_certificate
theorem olderRequiredTable02Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable02SelectedLiteral olderRequiredTable02Predicate olderRequiredTable02SelectedWitness := olderRequiredTable02_unit_cost_certificate
theorem olderRequiredTable02Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable02SelectedQubo)
    (fun x => if olderRequiredTable02Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable02Selected_literal_correct olderRequiredTable02Selected_unit_cost_certificate
theorem olderRequiredTable02Selected_metrics : quboSupportSize olderRequiredTable02SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable02SelectedQubo = 3 ∧
    olderRequiredTable02SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable02SelectedQubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable02_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable02Qubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable02_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable02Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable02Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable02Literal olderRequiredTable02Predicate olderRequiredTable02Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable02Qubo) (fun x => if olderRequiredTable02Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable02Qubo = 9 ∧ quboCoefficientBound olderRequiredTable02Qubo = 3 ∧ olderRequiredTable02Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable02Qubo (tableNonconstantIndex i)) = 17 ∧
    ternaryMinimumOneAuxiliary 107 ∧
    (∀ a b c s, olderRequiredTable02SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable02SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable02SelectedLiteral olderRequiredTable02Predicate olderRequiredTable02SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable02SelectedQubo) (fun x => if olderRequiredTable02Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable02SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable02SelectedQubo = 3 ∧ olderRequiredTable02SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable02SelectedQubo (tableNonconstantIndex i)) = 17 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable02Predicate) →
      (∀ a b c, olderRequiredTable02Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable02Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable02SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable02SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable02SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable02_literal_correct, olderRequiredTable02_literal_certificate, olderRequiredTable02_realizes_unit_cost, olderRequiredTable02_coefficient_metrics.1,
    olderRequiredTable02_coefficient_metrics.2.1, olderRequiredTable02_coefficient_metrics.2.2, olderRequiredTable02_printed_L1, olderRequiredTable02_minimum_one_auxiliary,
    olderRequiredTable02Selected_literal_correct, olderRequiredTable02Selected_literal_certificate, olderRequiredTable02Selected_realizes_unit_cost,
    olderRequiredTable02Selected_metrics.1, olderRequiredTable02Selected_metrics.2.1, olderRequiredTable02Selected_metrics.2.2.1, olderRequiredTable02Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable02_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable02_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable02_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable02_coefficient_metrics.1, olderRequiredTable02Selected_metrics.1, olderRequiredTable02Selected_metrics.2.1, olderRequiredTable02Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
