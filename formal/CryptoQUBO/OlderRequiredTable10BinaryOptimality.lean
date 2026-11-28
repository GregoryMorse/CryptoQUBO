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
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable10Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 8, 15}
def olderRequiredTable10Binary0False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 6), (1, 11), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk0_check :
    olderRequiredTable10Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk0 olderRequiredTable10Binary0Chunk0_check
def olderRequiredTable10Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 11), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk1_check :
    olderRequiredTable10Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk1 olderRequiredTable10Binary0Chunk1_check
def olderRequiredTable10Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 7), (1, 11), (1, 12), (1, 13)], [(1, 4), (1, 8), (2, 15)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11), (1, 13)], [(1, 0), (1, 8), (2, 15)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 13)], [(1, 0), (1, 4), (2, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk2_check :
    olderRequiredTable10Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk2 olderRequiredTable10Binary0Chunk2_check
def olderRequiredTable10Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk3_check :
    olderRequiredTable10Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk3 olderRequiredTable10Binary0Chunk3_check
def olderRequiredTable10Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 7), (1, 11), (1, 12), (1, 13)], [(1, 0), (1, 8), (2, 15)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11), (1, 13)], [(1, 2), (1, 8), (2, 15)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 13)], [(1, 0), (1, 2), (2, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable10Binary0Chunk4_check :
    olderRequiredTable10Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk4 olderRequiredTable10Binary0Chunk4_check
def olderRequiredTable10Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 12), (1, 13)], [(2, 0), (1, 8), (2, 15)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 10), (1, 11), (1, 13)], [(2, 0), (1, 8), (2, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 10), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk5_check :
    olderRequiredTable10Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk5 olderRequiredTable10Binary0Chunk5_check
def olderRequiredTable10Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11), (1, 13)], [(1, 0), (1, 2), (2, 15)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 13)], [(1, 2), (1, 4), (2, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk6_check :
    olderRequiredTable10Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk6 olderRequiredTable10Binary0Chunk6_check
def olderRequiredTable10Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 12), (1, 13)], [(1, 0), (2, 4), (2, 15)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 10), (1, 11), (1, 13)], [(2, 0), (1, 4), (2, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk7_check :
    olderRequiredTable10Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk7 olderRequiredTable10Binary0Chunk7_check
def olderRequiredTable10Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 12), (1, 13)], [(2, 0), (1, 2), (2, 15)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 10), (1, 11), (1, 13)], [(1, 0), (2, 2), (2, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 10), (1, 11), (1, 12), (1, 13)], [(4, 0), (2, 15)]⟩]
theorem olderRequiredTable10Binary0Chunk8_check :
    olderRequiredTable10Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False) = true := by decide
theorem olderRequiredTable10Binary0Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary0Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False olderRequiredTable10Binary0Chunk8 olderRequiredTable10Binary0Chunk8_check
def olderRequiredTable10Binary0Certificates : List TableSupportCertificate := olderRequiredTable10Binary0Chunk0 ++ (olderRequiredTable10Binary0Chunk1 ++ (olderRequiredTable10Binary0Chunk2 ++ (olderRequiredTable10Binary0Chunk3 ++ (olderRequiredTable10Binary0Chunk4 ++ (olderRequiredTable10Binary0Chunk5 ++ (olderRequiredTable10Binary0Chunk6 ++ (olderRequiredTable10Binary0Chunk7 ++ (olderRequiredTable10Binary0Chunk8))))))))
theorem olderRequiredTable10Binary0_all_checked : ∀ c ∈ olderRequiredTable10Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False := by
  intro c hc
  simp only [olderRequiredTable10Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary0Chunk0_checked c h0
  · exact olderRequiredTable10Binary0Chunk1_checked c h1
  · exact olderRequiredTable10Binary0Chunk2_checked c h2
  · exact olderRequiredTable10Binary0Chunk3_checked c h3
  · exact olderRequiredTable10Binary0Chunk4_checked c h4
  · exact olderRequiredTable10Binary0Chunk5_checked c h5
  · exact olderRequiredTable10Binary0Chunk6_checked c h6
  · exact olderRequiredTable10Binary0Chunk7_checked c h7
  · exact olderRequiredTable10Binary0Chunk8_checked c h8
theorem olderRequiredTable10Binary0_support_list_exact :
    olderRequiredTable10Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary0Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary0_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary0Zeros olderRequiredTable10Binary0False
    olderRequiredTable10Binary0Certificates 6 (by decide) olderRequiredTable10Binary0_all_checked olderRequiredTable10Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 9, 14}
def olderRequiredTable10Binary1False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 7), (1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk0_check :
    olderRequiredTable10Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk0 olderRequiredTable10Binary1Chunk0_check
def olderRequiredTable10Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 6), (1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 13)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 6), (1, 11), (1, 13)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk1_check :
    olderRequiredTable10Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk1 olderRequiredTable10Binary1Chunk1_check
def olderRequiredTable10Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk2_check :
    olderRequiredTable10Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk2 olderRequiredTable10Binary1Chunk2_check
def olderRequiredTable10Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 6), (1, 11), (1, 13)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderRequiredTable10Binary1Chunk3_check :
    olderRequiredTable10Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk3 olderRequiredTable10Binary1Chunk3_check
def olderRequiredTable10Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(-1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 10), (1, 13)], [(-1, 1), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(-1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 10), (1, 13)], [(-1, 1), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(-2, 1), (1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk4_check :
    olderRequiredTable10Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk4 olderRequiredTable10Binary1Chunk4_check
def olderRequiredTable10Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 1), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 6), (1, 11)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 6), (1, 10), (1, 11)], [(1, 3), (-1, 5), (1, 9), (2, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk5_check :
    olderRequiredTable10Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk5 olderRequiredTable10Binary1Chunk5_check
def olderRequiredTable10Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk6_check :
    olderRequiredTable10Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk6 olderRequiredTable10Binary1Chunk6_check
def olderRequiredTable10Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(-1, 1), (1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 9), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 1), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(-1, 1), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(-2, 1), (1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk7_check :
    olderRequiredTable10Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk7 olderRequiredTable10Binary1Chunk7_check
def olderRequiredTable10Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 5), (-1, 9), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(-1, 3), (1, 5), (2, 9), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (-1, 5), (2, 9), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(-2, 1), (1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 1), (1, 14)]⟩]
theorem olderRequiredTable10Binary1Chunk8_check :
    olderRequiredTable10Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False) = true := by decide
theorem olderRequiredTable10Binary1Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary1Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False olderRequiredTable10Binary1Chunk8 olderRequiredTable10Binary1Chunk8_check
def olderRequiredTable10Binary1Certificates : List TableSupportCertificate := olderRequiredTable10Binary1Chunk0 ++ (olderRequiredTable10Binary1Chunk1 ++ (olderRequiredTable10Binary1Chunk2 ++ (olderRequiredTable10Binary1Chunk3 ++ (olderRequiredTable10Binary1Chunk4 ++ (olderRequiredTable10Binary1Chunk5 ++ (olderRequiredTable10Binary1Chunk6 ++ (olderRequiredTable10Binary1Chunk7 ++ (olderRequiredTable10Binary1Chunk8))))))))
theorem olderRequiredTable10Binary1_all_checked : ∀ c ∈ olderRequiredTable10Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False := by
  intro c hc
  simp only [olderRequiredTable10Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary1Chunk0_checked c h0
  · exact olderRequiredTable10Binary1Chunk1_checked c h1
  · exact olderRequiredTable10Binary1Chunk2_checked c h2
  · exact olderRequiredTable10Binary1Chunk3_checked c h3
  · exact olderRequiredTable10Binary1Chunk4_checked c h4
  · exact olderRequiredTable10Binary1Chunk5_checked c h5
  · exact olderRequiredTable10Binary1Chunk6_checked c h6
  · exact olderRequiredTable10Binary1Chunk7_checked c h7
  · exact olderRequiredTable10Binary1Chunk8_checked c h8
theorem olderRequiredTable10Binary1_support_list_exact :
    olderRequiredTable10Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary1Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary1_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary1Zeros olderRequiredTable10Binary1False
    olderRequiredTable10Binary1Certificates 6 (by decide) olderRequiredTable10Binary1_all_checked olderRequiredTable10Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 9, 14}
def olderRequiredTable10Binary2False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 6), (1, 10), (1, 13)], [(-1, 0), (1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk0_check :
    olderRequiredTable10Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk0 olderRequiredTable10Binary2Chunk0_check
def olderRequiredTable10Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(-1, 0), (1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable10Binary2Chunk1_check :
    olderRequiredTable10Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk1 olderRequiredTable10Binary2Chunk1_check
def olderRequiredTable10Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk2_check :
    olderRequiredTable10Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk2 olderRequiredTable10Binary2Chunk2_check
def olderRequiredTable10Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 9), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk3_check :
    olderRequiredTable10Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk3 olderRequiredTable10Binary2Chunk3_check
def olderRequiredTable10Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk4_check :
    olderRequiredTable10Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk4 olderRequiredTable10Binary2Chunk4_check
def olderRequiredTable10Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(-1, 0), (2, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(-1, 0), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩]
theorem olderRequiredTable10Binary2Chunk5_check :
    olderRequiredTable10Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk5 olderRequiredTable10Binary2Chunk5_check
def olderRequiredTable10Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(-1, 0), (1, 4), (2, 9), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable10Binary2Chunk6_check :
    olderRequiredTable10Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk6 olderRequiredTable10Binary2Chunk6_check
def olderRequiredTable10Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(-1, 0), (1, 2), (2, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk7_check :
    olderRequiredTable10Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk7 olderRequiredTable10Binary2Chunk7_check
def olderRequiredTable10Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩]
theorem olderRequiredTable10Binary2Chunk8_check :
    olderRequiredTable10Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False) = true := by decide
theorem olderRequiredTable10Binary2Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary2Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False olderRequiredTable10Binary2Chunk8 olderRequiredTable10Binary2Chunk8_check
def olderRequiredTable10Binary2Certificates : List TableSupportCertificate := olderRequiredTable10Binary2Chunk0 ++ (olderRequiredTable10Binary2Chunk1 ++ (olderRequiredTable10Binary2Chunk2 ++ (olderRequiredTable10Binary2Chunk3 ++ (olderRequiredTable10Binary2Chunk4 ++ (olderRequiredTable10Binary2Chunk5 ++ (olderRequiredTable10Binary2Chunk6 ++ (olderRequiredTable10Binary2Chunk7 ++ (olderRequiredTable10Binary2Chunk8))))))))
theorem olderRequiredTable10Binary2_all_checked : ∀ c ∈ olderRequiredTable10Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False := by
  intro c hc
  simp only [olderRequiredTable10Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary2Chunk0_checked c h0
  · exact olderRequiredTable10Binary2Chunk1_checked c h1
  · exact olderRequiredTable10Binary2Chunk2_checked c h2
  · exact olderRequiredTable10Binary2Chunk3_checked c h3
  · exact olderRequiredTable10Binary2Chunk4_checked c h4
  · exact olderRequiredTable10Binary2Chunk5_checked c h5
  · exact olderRequiredTable10Binary2Chunk6_checked c h6
  · exact olderRequiredTable10Binary2Chunk7_checked c h7
  · exact olderRequiredTable10Binary2Chunk8_checked c h8
theorem olderRequiredTable10Binary2_support_list_exact :
    olderRequiredTable10Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary2Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary2_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary2Zeros olderRequiredTable10Binary2False
    olderRequiredTable10Binary2Certificates 6 (by decide) olderRequiredTable10Binary2_all_checked olderRequiredTable10Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 8, 15}
def olderRequiredTable10Binary3False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 7), (1, 11), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk0_check :
    olderRequiredTable10Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk0 olderRequiredTable10Binary3Chunk0_check
def olderRequiredTable10Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 12)], [(-1, 3), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk1_check :
    olderRequiredTable10Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk1 olderRequiredTable10Binary3Chunk1_check
def olderRequiredTable10Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (-1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk2_check :
    olderRequiredTable10Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk2 olderRequiredTable10Binary3Chunk2_check
def olderRequiredTable10Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 11), (1, 12)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 10)], [(1, 3), (-1, 5), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 13)], [(-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 3), (-1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderRequiredTable10Binary3Chunk3_check :
    olderRequiredTable10Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk3 olderRequiredTable10Binary3Chunk3_check
def olderRequiredTable10Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk4_check :
    olderRequiredTable10Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk4 olderRequiredTable10Binary3Chunk4_check
def olderRequiredTable10Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 1), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(2, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(3, 1), (-1, 3), (-1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-3, 1), (1, 3), (1, 5), (3, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(-1, 1), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk5_check :
    olderRequiredTable10Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk5 olderRequiredTable10Binary3Chunk5_check
def olderRequiredTable10Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(-1, 1), (1, 5), (2, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (-1, 3), (1, 5), (3, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable10Binary3Chunk6_check :
    olderRequiredTable10Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk6 olderRequiredTable10Binary3Chunk6_check
def olderRequiredTable10Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 8), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(2, 1), (-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 13)], [(-1, 1), (1, 3), (2, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (-1, 5), (3, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 8), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk7_check :
    olderRequiredTable10Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk7 olderRequiredTable10Binary3Chunk7_check
def olderRequiredTable10Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(2, 8), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 1), (-1, 3), (2, 8), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (-1, 3), (-1, 5), (3, 8), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(3, 1), (-1, 3), (1, 15)]⟩]
theorem olderRequiredTable10Binary3Chunk8_check :
    olderRequiredTable10Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False) = true := by decide
theorem olderRequiredTable10Binary3Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary3Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False olderRequiredTable10Binary3Chunk8 olderRequiredTable10Binary3Chunk8_check
def olderRequiredTable10Binary3Certificates : List TableSupportCertificate := olderRequiredTable10Binary3Chunk0 ++ (olderRequiredTable10Binary3Chunk1 ++ (olderRequiredTable10Binary3Chunk2 ++ (olderRequiredTable10Binary3Chunk3 ++ (olderRequiredTable10Binary3Chunk4 ++ (olderRequiredTable10Binary3Chunk5 ++ (olderRequiredTable10Binary3Chunk6 ++ (olderRequiredTable10Binary3Chunk7 ++ (olderRequiredTable10Binary3Chunk8))))))))
theorem olderRequiredTable10Binary3_all_checked : ∀ c ∈ olderRequiredTable10Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False := by
  intro c hc
  simp only [olderRequiredTable10Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary3Chunk0_checked c h0
  · exact olderRequiredTable10Binary3Chunk1_checked c h1
  · exact olderRequiredTable10Binary3Chunk2_checked c h2
  · exact olderRequiredTable10Binary3Chunk3_checked c h3
  · exact olderRequiredTable10Binary3Chunk4_checked c h4
  · exact olderRequiredTable10Binary3Chunk5_checked c h5
  · exact olderRequiredTable10Binary3Chunk6_checked c h6
  · exact olderRequiredTable10Binary3Chunk7_checked c h7
  · exact olderRequiredTable10Binary3Chunk8_checked c h8
theorem olderRequiredTable10Binary3_support_list_exact :
    olderRequiredTable10Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary3Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary3_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary3Zeros olderRequiredTable10Binary3False
    olderRequiredTable10Binary3Certificates 6 (by decide) olderRequiredTable10Binary3_all_checked olderRequiredTable10Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 8, 14}
def olderRequiredTable10Binary4False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(2, 6), (1, 11), (1, 13)], [(-2, 0), (2, 2), (2, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk0_check :
    olderRequiredTable10Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk0 olderRequiredTable10Binary4Chunk0_check
def olderRequiredTable10Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 7), (1, 10), (1, 12)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk1_check :
    olderRequiredTable10Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk1 olderRequiredTable10Binary4Chunk1_check
def olderRequiredTable10Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk2_check :
    olderRequiredTable10Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk2 olderRequiredTable10Binary4Chunk2_check
def olderRequiredTable10Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk3_check :
    olderRequiredTable10Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk3 olderRequiredTable10Binary4Chunk3_check
def olderRequiredTable10Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable10Binary4Chunk4_check :
    olderRequiredTable10Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk4 olderRequiredTable10Binary4Chunk4_check
def olderRequiredTable10Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩]
theorem olderRequiredTable10Binary4Chunk5_check :
    olderRequiredTable10Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk5 olderRequiredTable10Binary4Chunk5_check
def olderRequiredTable10Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk6_check :
    olderRequiredTable10Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk6 olderRequiredTable10Binary4Chunk6_check
def olderRequiredTable10Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩]
theorem olderRequiredTable10Binary4Chunk7_check :
    olderRequiredTable10Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk7 olderRequiredTable10Binary4Chunk7_check
def olderRequiredTable10Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 5), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩]
theorem olderRequiredTable10Binary4Chunk8_check :
    olderRequiredTable10Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False) = true := by decide
theorem olderRequiredTable10Binary4Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary4Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False olderRequiredTable10Binary4Chunk8 olderRequiredTable10Binary4Chunk8_check
def olderRequiredTable10Binary4Certificates : List TableSupportCertificate := olderRequiredTable10Binary4Chunk0 ++ (olderRequiredTable10Binary4Chunk1 ++ (olderRequiredTable10Binary4Chunk2 ++ (olderRequiredTable10Binary4Chunk3 ++ (olderRequiredTable10Binary4Chunk4 ++ (olderRequiredTable10Binary4Chunk5 ++ (olderRequiredTable10Binary4Chunk6 ++ (olderRequiredTable10Binary4Chunk7 ++ (olderRequiredTable10Binary4Chunk8))))))))
theorem olderRequiredTable10Binary4_all_checked : ∀ c ∈ olderRequiredTable10Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False := by
  intro c hc
  simp only [olderRequiredTable10Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary4Chunk0_checked c h0
  · exact olderRequiredTable10Binary4Chunk1_checked c h1
  · exact olderRequiredTable10Binary4Chunk2_checked c h2
  · exact olderRequiredTable10Binary4Chunk3_checked c h3
  · exact olderRequiredTable10Binary4Chunk4_checked c h4
  · exact olderRequiredTable10Binary4Chunk5_checked c h5
  · exact olderRequiredTable10Binary4Chunk6_checked c h6
  · exact olderRequiredTable10Binary4Chunk7_checked c h7
  · exact olderRequiredTable10Binary4Chunk8_checked c h8
theorem olderRequiredTable10Binary4_support_list_exact :
    olderRequiredTable10Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary4Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary4_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary4Zeros olderRequiredTable10Binary4False
    olderRequiredTable10Binary4Certificates 6 (by decide) olderRequiredTable10Binary4_all_checked olderRequiredTable10Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 9, 15}
def olderRequiredTable10Binary5False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk0_check :
    olderRequiredTable10Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk0 olderRequiredTable10Binary5Chunk0_check
def olderRequiredTable10Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 11)], [(1, 1), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 7), (1, 11), (1, 13)], [(1, 1), (2, 15)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable10Binary5Chunk1_check :
    olderRequiredTable10Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk1 olderRequiredTable10Binary5Chunk1_check
def olderRequiredTable10Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 12)], [(-1, 3), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (-1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-3, 1), (1, 3), (3, 4), (1, 9), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk2_check :
    olderRequiredTable10Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk2 olderRequiredTable10Binary5Chunk2_check
def olderRequiredTable10Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 7), (1, 10), (1, 12)], [(-2, 1), (1, 3), (2, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(-1, 1), (1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 7), (1, 11), (1, 13)], [(1, 1), (2, 15)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 3), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 3), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 9), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk3_check :
    olderRequiredTable10Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk3 olderRequiredTable10Binary5Chunk3_check
def olderRequiredTable10Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(-1, 1), (2, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (-1, 3), (3, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 1), (2, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk4_check :
    olderRequiredTable10Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk4 olderRequiredTable10Binary5Chunk4_check
def olderRequiredTable10Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 1), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 1), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(2, 1), (-1, 3), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(-1, 1), (1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩]
theorem olderRequiredTable10Binary5Chunk5_check :
    olderRequiredTable10Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk5 olderRequiredTable10Binary5Chunk5_check
def olderRequiredTable10Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 1), (1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk6_check :
    olderRequiredTable10Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk6 olderRequiredTable10Binary5Chunk6_check
def olderRequiredTable10Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(-1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 1), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 1), (1, 4), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(3, 1), (-1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(2, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (3, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 3), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk7_check :
    olderRequiredTable10Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk7 olderRequiredTable10Binary5Chunk7_check
def olderRequiredTable10Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(2, 4), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (-1, 3), (3, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 1), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(-1, 3), (2, 4), (1, 9), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(3, 1), (-1, 3), (1, 15)]⟩]
theorem olderRequiredTable10Binary5Chunk8_check :
    olderRequiredTable10Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False) = true := by decide
theorem olderRequiredTable10Binary5Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary5Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False olderRequiredTable10Binary5Chunk8 olderRequiredTable10Binary5Chunk8_check
def olderRequiredTable10Binary5Certificates : List TableSupportCertificate := olderRequiredTable10Binary5Chunk0 ++ (olderRequiredTable10Binary5Chunk1 ++ (olderRequiredTable10Binary5Chunk2 ++ (olderRequiredTable10Binary5Chunk3 ++ (olderRequiredTable10Binary5Chunk4 ++ (olderRequiredTable10Binary5Chunk5 ++ (olderRequiredTable10Binary5Chunk6 ++ (olderRequiredTable10Binary5Chunk7 ++ (olderRequiredTable10Binary5Chunk8))))))))
theorem olderRequiredTable10Binary5_all_checked : ∀ c ∈ olderRequiredTable10Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False := by
  intro c hc
  simp only [olderRequiredTable10Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary5Chunk0_checked c h0
  · exact olderRequiredTable10Binary5Chunk1_checked c h1
  · exact olderRequiredTable10Binary5Chunk2_checked c h2
  · exact olderRequiredTable10Binary5Chunk3_checked c h3
  · exact olderRequiredTable10Binary5Chunk4_checked c h4
  · exact olderRequiredTable10Binary5Chunk5_checked c h5
  · exact olderRequiredTable10Binary5Chunk6_checked c h6
  · exact olderRequiredTable10Binary5Chunk7_checked c h7
  · exact olderRequiredTable10Binary5Chunk8_checked c h8
theorem olderRequiredTable10Binary5_support_list_exact :
    olderRequiredTable10Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary5Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary5_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary5Zeros olderRequiredTable10Binary5False
    olderRequiredTable10Binary5Certificates 6 (by decide) olderRequiredTable10Binary5_all_checked olderRequiredTable10Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 8, 14}
def olderRequiredTable10Binary6False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 12)], [(1, 1), (-1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 12)], [(1, 1), (-1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 12)], [(1, 1), (-1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 8), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk0_check :
    olderRequiredTable10Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk0 olderRequiredTable10Binary6Chunk0_check
def olderRequiredTable10Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk1_check :
    olderRequiredTable10Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk1 olderRequiredTable10Binary6Chunk1_check
def olderRequiredTable10Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 7)], [(1, 3), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 8), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk2_check :
    olderRequiredTable10Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk2 olderRequiredTable10Binary6Chunk2_check
def olderRequiredTable10Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 11)], [(1, 3), (-1, 4), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk3_check :
    olderRequiredTable10Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk3 olderRequiredTable10Binary6Chunk3_check
def olderRequiredTable10Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable10Binary6Chunk4_check :
    olderRequiredTable10Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk4 olderRequiredTable10Binary6Chunk4_check
def olderRequiredTable10Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 8), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7)], [(1, 3), (1, 4), (-1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 7)], [(1, 3), (1, 4), (-1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk5_check :
    olderRequiredTable10Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk5 olderRequiredTable10Binary6Chunk5_check
def olderRequiredTable10Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk6_check :
    olderRequiredTable10Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk6 olderRequiredTable10Binary6Chunk6_check
def olderRequiredTable10Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (2, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(-1, 1), (1, 3), (2, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk7_check :
    olderRequiredTable10Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk7 olderRequiredTable10Binary6Chunk7_check
def olderRequiredTable10Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 1), (1, 3), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(2, 4), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 4), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 4), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 1), (1, 14)]⟩]
theorem olderRequiredTable10Binary6Chunk8_check :
    olderRequiredTable10Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False) = true := by decide
theorem olderRequiredTable10Binary6Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary6Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False olderRequiredTable10Binary6Chunk8 olderRequiredTable10Binary6Chunk8_check
def olderRequiredTable10Binary6Certificates : List TableSupportCertificate := olderRequiredTable10Binary6Chunk0 ++ (olderRequiredTable10Binary6Chunk1 ++ (olderRequiredTable10Binary6Chunk2 ++ (olderRequiredTable10Binary6Chunk3 ++ (olderRequiredTable10Binary6Chunk4 ++ (olderRequiredTable10Binary6Chunk5 ++ (olderRequiredTable10Binary6Chunk6 ++ (olderRequiredTable10Binary6Chunk7 ++ (olderRequiredTable10Binary6Chunk8))))))))
theorem olderRequiredTable10Binary6_all_checked : ∀ c ∈ olderRequiredTable10Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False := by
  intro c hc
  simp only [olderRequiredTable10Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary6Chunk0_checked c h0
  · exact olderRequiredTable10Binary6Chunk1_checked c h1
  · exact olderRequiredTable10Binary6Chunk2_checked c h2
  · exact olderRequiredTable10Binary6Chunk3_checked c h3
  · exact olderRequiredTable10Binary6Chunk4_checked c h4
  · exact olderRequiredTable10Binary6Chunk5_checked c h5
  · exact olderRequiredTable10Binary6Chunk6_checked c h6
  · exact olderRequiredTable10Binary6Chunk7_checked c h7
  · exact olderRequiredTable10Binary6Chunk8_checked c h8
theorem olderRequiredTable10Binary6_support_list_exact :
    olderRequiredTable10Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary6Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary6_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary6Zeros olderRequiredTable10Binary6False
    olderRequiredTable10Binary6Certificates 6 (by decide) olderRequiredTable10Binary6_all_checked olderRequiredTable10Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable10Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 9, 15}
def olderRequiredTable10Binary7False : Finset (Fin 16) := {6, 7, 10, 11, 12, 13}
def olderRequiredTable10Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 6), (1, 7)], [(1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(2, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (2, 15)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(-1, 0), (1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk0_check :
    olderRequiredTable10Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk0 olderRequiredTable10Binary7Chunk0_check
def olderRequiredTable10Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 11)], [(1, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 7), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk1_check :
    olderRequiredTable10Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk1 olderRequiredTable10Binary7Chunk1_check
def olderRequiredTable10Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 7), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 11)], [(1, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 2), (-2, 5), (1, 9), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk2_check :
    olderRequiredTable10Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk2 olderRequiredTable10Binary7Chunk2_check
def olderRequiredTable10Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 11), (1, 12)], [(1, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 9), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk3_check :
    olderRequiredTable10Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk3 olderRequiredTable10Binary7Chunk3_check
def olderRequiredTable10Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6), (1, 11), (1, 13)], [(1, 0), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 7), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 11), (1, 12)], [(1, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(2, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 7), (1, 11), (1, 13)], [(1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(2, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk4_check :
    olderRequiredTable10Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk4 olderRequiredTable10Binary7Chunk4_check
def olderRequiredTable10Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 13)], [(1, 0), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 0), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 9), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 2), (1, 5), (-2, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 7), (1, 11), (1, 13)], [(-1, 0), (1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 10), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk5_check :
    olderRequiredTable10Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk5_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk5 olderRequiredTable10Binary7Chunk5_check
def olderRequiredTable10Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 11), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk6_check :
    olderRequiredTable10Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk6_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk6 olderRequiredTable10Binary7Chunk6_check
def olderRequiredTable10Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk7_check :
    olderRequiredTable10Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk7_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk7 olderRequiredTable10Binary7Chunk7_check
def olderRequiredTable10Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 7), (1, 11), (1, 13)], [(-1, 0), (1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(3, 0), (1, 2), (-1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 13)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 0), (1, 5), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(3, 0), (-1, 9), (1, 15)]⟩]
theorem olderRequiredTable10Binary7Chunk8_check :
    olderRequiredTable10Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False) = true := by decide
theorem olderRequiredTable10Binary7Chunk8_checked : ∀ c ∈ olderRequiredTable10Binary7Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False olderRequiredTable10Binary7Chunk8 olderRequiredTable10Binary7Chunk8_check
def olderRequiredTable10Binary7Certificates : List TableSupportCertificate := olderRequiredTable10Binary7Chunk0 ++ (olderRequiredTable10Binary7Chunk1 ++ (olderRequiredTable10Binary7Chunk2 ++ (olderRequiredTable10Binary7Chunk3 ++ (olderRequiredTable10Binary7Chunk4 ++ (olderRequiredTable10Binary7Chunk5 ++ (olderRequiredTable10Binary7Chunk6 ++ (olderRequiredTable10Binary7Chunk7 ++ (olderRequiredTable10Binary7Chunk8))))))))
theorem olderRequiredTable10Binary7_all_checked : ∀ c ∈ olderRequiredTable10Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False := by
  intro c hc
  simp only [olderRequiredTable10Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable10Binary7Chunk0_checked c h0
  · exact olderRequiredTable10Binary7Chunk1_checked c h1
  · exact olderRequiredTable10Binary7Chunk2_checked c h2
  · exact olderRequiredTable10Binary7Chunk3_checked c h3
  · exact olderRequiredTable10Binary7Chunk4_checked c h4
  · exact olderRequiredTable10Binary7Chunk5_checked c h5
  · exact olderRequiredTable10Binary7Chunk6_checked c h6
  · exact olderRequiredTable10Binary7Chunk7_checked c h7
  · exact olderRequiredTable10Binary7Chunk8_checked c h8
theorem olderRequiredTable10Binary7_support_list_exact :
    olderRequiredTable10Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable10Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable10Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable10Binary7Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable10Binary7_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable10Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable10Binary7Zeros olderRequiredTable10Binary7False
    olderRequiredTable10Binary7Certificates 6 (by decide) olderRequiredTable10Binary7_all_checked olderRequiredTable10Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable10Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable10Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable10_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    7 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable10Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable10Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable10Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  omega
theorem olderRequiredTable10Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable10Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable10Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 27 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable10Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable10Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable10Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he10 he11 he12 he13 hz2 hz4 hz9 hz14
  omega
theorem olderRequiredTable10Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable10Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 he12 hz2 hz4 hz9 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable10Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 20 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable10Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable10Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 1| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he11 he12 hz3 hz8 hz15
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable10Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he12 he13 hz2 hz5 hz8 hz14
  omega
theorem olderRequiredTable10Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary4_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable10Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he12 hz2 hz5 hz8 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable10Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 20 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz1 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable10Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable10Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 0| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he11 he12 hz3 hz4 hz15
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable10Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 hz3 hz4 hz8 hz14
  omega
theorem olderRequiredTable10Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable10Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable10Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he12 hz3 hz4 hz8 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable10Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 20 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he13 hz0 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable10Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable10Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable10Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable10Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 0| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable10Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he10 he13 hz2 hz5 hz15
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable10Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
    )
  exact h
theorem olderRequiredTable10Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simp [olderRequiredTable10Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary0False] at hi
      · simp [olderRequiredTable10Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
    )
  exact h
theorem olderRequiredTable10Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simp [olderRequiredTable10Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary1False] at hi
      · simp [olderRequiredTable10Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
    )
  exact h
theorem olderRequiredTable10Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simp [olderRequiredTable10Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary2False] at hi
      · simp [olderRequiredTable10Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
    )
  exact h
theorem olderRequiredTable10Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simp [olderRequiredTable10Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary3False] at hi
      · simp [olderRequiredTable10Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
    )
  exact h
theorem olderRequiredTable10Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simp [olderRequiredTable10Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary4False] at hi
      · simp [olderRequiredTable10Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
    )
  exact h
theorem olderRequiredTable10Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simp [olderRequiredTable10Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary5False] at hi
      · simp [olderRequiredTable10Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
    )
  exact h
theorem olderRequiredTable10Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simp [olderRequiredTable10Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable10Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary6False] at hi
      · simp [olderRequiredTable10Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable10Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
    )
  exact h
theorem olderRequiredTable10Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable10Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simp [olderRequiredTable10Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc false true true true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable10Predicate henc true true false true (by decide)
      · simp [olderRequiredTable10Binary7False] at hi
      · simp [olderRequiredTable10Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable10_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable10Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable10Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable10_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate))
    (hw : ∀ a b c, olderRequiredTable10Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable10Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable10Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable10SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness false true false a b
def olderRequiredTable10SelectedLiteral (a b c s : Bool) : Int := 3 * bit a - 2 * bit a * bit b - 2 * bit a * bit c - 3 * bit a * bit s + bit b * bit c + 3 * bit b * bit s + 3 * bit c * bit s
def olderRequiredTable10SelectedTerms : List (QTerm 4) := [.linear 3 0, .product (-2) 0 1, .product (-2) 0 2, .product (-3) 0 3, .product 1 1 2, .product 3 1 3, .product 3 2 3]
def olderRequiredTable10SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable10SelectedTerms
theorem olderRequiredTable10Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable10SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable10SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable10Selected_literal_certificate : TernaryTableCertificate olderRequiredTable10SelectedLiteral olderRequiredTable10Predicate olderRequiredTable10SelectedWitness := by decide
theorem olderRequiredTable10Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable10SelectedLiteral olderRequiredTable10Predicate olderRequiredTable10SelectedWitness := by decide
theorem olderRequiredTable10Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable10SelectedQubo)
    (fun x => if olderRequiredTable10Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable10Selected_literal_correct olderRequiredTable10Selected_unit_cost_certificate
theorem olderRequiredTable10Selected_metrics : quboSupportSize olderRequiredTable10SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable10SelectedQubo = 3 ∧
    olderRequiredTable10SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable10SelectedQubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable10_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable10Qubo (tableNonconstantIndex i)) = 18 := by decide
theorem olderRequiredTable10_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable10Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable10Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable10Literal olderRequiredTable10Predicate olderRequiredTable10Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable10Qubo) (fun x => if olderRequiredTable10Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable10Qubo = 7 ∧ quboCoefficientBound olderRequiredTable10Qubo = 6 ∧ olderRequiredTable10Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable10Qubo (tableNonconstantIndex i)) = 18 ∧
    ternaryMinimumOneAuxiliary 151 ∧
    (∀ a b c s, olderRequiredTable10SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable10SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable10SelectedLiteral olderRequiredTable10Predicate olderRequiredTable10SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable10SelectedQubo) (fun x => if olderRequiredTable10Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable10SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable10SelectedQubo = 3 ∧ olderRequiredTable10SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable10SelectedQubo (tableNonconstantIndex i)) = 17 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable10Predicate) →
      (∀ a b c, olderRequiredTable10Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable10Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable10SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable10SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable10SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable10_literal_correct, olderRequiredTable10_literal_certificate, olderRequiredTable10_realizes_unit_cost, olderRequiredTable10_coefficient_metrics.1,
    olderRequiredTable10_coefficient_metrics.2.1, olderRequiredTable10_coefficient_metrics.2.2, olderRequiredTable10_printed_L1, olderRequiredTable10_minimum_one_auxiliary,
    olderRequiredTable10Selected_literal_correct, olderRequiredTable10Selected_literal_certificate, olderRequiredTable10Selected_realizes_unit_cost,
    olderRequiredTable10Selected_metrics.1, olderRequiredTable10Selected_metrics.2.1, olderRequiredTable10Selected_metrics.2.2.1, olderRequiredTable10Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable10_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable10_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable10_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable10_coefficient_metrics.1, olderRequiredTable10Selected_metrics.1, olderRequiredTable10Selected_metrics.2.1, olderRequiredTable10Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
