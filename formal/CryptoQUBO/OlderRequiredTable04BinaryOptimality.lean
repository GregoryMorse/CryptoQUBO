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
def olderRequiredTable04Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 6, 10, 13}
def olderRequiredTable04Binary0False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩]
theorem olderRequiredTable04Binary0Chunk0_check :
    olderRequiredTable04Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk0 olderRequiredTable04Binary0Chunk0_check
def olderRequiredTable04Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩]
theorem olderRequiredTable04Binary0Chunk1_check :
    olderRequiredTable04Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk1 olderRequiredTable04Binary0Chunk1_check
def olderRequiredTable04Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 4), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary0Chunk2_check :
    olderRequiredTable04Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk2 olderRequiredTable04Binary0Chunk2_check
def olderRequiredTable04Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary0Chunk3_check :
    olderRequiredTable04Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk3 olderRequiredTable04Binary0Chunk3_check
def olderRequiredTable04Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 9), (1, 14)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderRequiredTable04Binary0Chunk4_check :
    olderRequiredTable04Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk4 olderRequiredTable04Binary0Chunk4_check
def olderRequiredTable04Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 9), (1, 14)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩]
theorem olderRequiredTable04Binary0Chunk5_check :
    olderRequiredTable04Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk5 olderRequiredTable04Binary0Chunk5_check
def olderRequiredTable04Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 15)], [(-1, 2), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 2), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary0Chunk6_check :
    olderRequiredTable04Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk6 olderRequiredTable04Binary0Chunk6_check
def olderRequiredTable04Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary0Chunk7_check :
    olderRequiredTable04Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk7 olderRequiredTable04Binary0Chunk7_check
def olderRequiredTable04Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary0Chunk8_check :
    olderRequiredTable04Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False) = true := by decide
theorem olderRequiredTable04Binary0Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary0Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False olderRequiredTable04Binary0Chunk8 olderRequiredTable04Binary0Chunk8_check
def olderRequiredTable04Binary0Certificates : List TableSupportCertificate := olderRequiredTable04Binary0Chunk0 ++ (olderRequiredTable04Binary0Chunk1 ++ (olderRequiredTable04Binary0Chunk2 ++ (olderRequiredTable04Binary0Chunk3 ++ (olderRequiredTable04Binary0Chunk4 ++ (olderRequiredTable04Binary0Chunk5 ++ (olderRequiredTable04Binary0Chunk6 ++ (olderRequiredTable04Binary0Chunk7 ++ (olderRequiredTable04Binary0Chunk8))))))))
theorem olderRequiredTable04Binary0_all_checked : ∀ c ∈ olderRequiredTable04Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False := by
  intro c hc
  simp only [olderRequiredTable04Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary0Chunk0_checked c h0
  · exact olderRequiredTable04Binary0Chunk1_checked c h1
  · exact olderRequiredTable04Binary0Chunk2_checked c h2
  · exact olderRequiredTable04Binary0Chunk3_checked c h3
  · exact olderRequiredTable04Binary0Chunk4_checked c h4
  · exact olderRequiredTable04Binary0Chunk5_checked c h5
  · exact olderRequiredTable04Binary0Chunk6_checked c h6
  · exact olderRequiredTable04Binary0Chunk7_checked c h7
  · exact olderRequiredTable04Binary0Chunk8_checked c h8
theorem olderRequiredTable04Binary0_support_list_exact :
    olderRequiredTable04Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary0Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary0_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary0Zeros olderRequiredTable04Binary0False
    olderRequiredTable04Binary0Certificates 6 (by decide) olderRequiredTable04Binary0_all_checked olderRequiredTable04Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 7, 11, 12}
def olderRequiredTable04Binary1False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 8), (1, 9)], [(1, 1), (-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 12)]⟩]
theorem olderRequiredTable04Binary1Chunk0_check :
    olderRequiredTable04Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk0 olderRequiredTable04Binary1Chunk0_check
def olderRequiredTable04Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 8), (1, 15)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩]
theorem olderRequiredTable04Binary1Chunk1_check :
    olderRequiredTable04Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk1 olderRequiredTable04Binary1Chunk1_check
def olderRequiredTable04Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(2, 1), (-2, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 8), (1, 14)], [(2, 1), (-2, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable04Binary1Chunk2_check :
    olderRequiredTable04Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk2 olderRequiredTable04Binary1Chunk2_check
def olderRequiredTable04Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(-1, 1), (1, 5), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 5), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable04Binary1Chunk3_check :
    olderRequiredTable04Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk3 olderRequiredTable04Binary1Chunk3_check
def olderRequiredTable04Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 5), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 5), (-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 9), (1, 14)], [(1, 5), (-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩]
theorem olderRequiredTable04Binary1Chunk4_check :
    olderRequiredTable04Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk4 olderRequiredTable04Binary1Chunk4_check
def olderRequiredTable04Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 5), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 8), (1, 14)], [(2, 1), (-2, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 3), (-1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩]
theorem olderRequiredTable04Binary1Chunk5_check :
    olderRequiredTable04Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk5 olderRequiredTable04Binary1Chunk5_check
def olderRequiredTable04Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩]
theorem olderRequiredTable04Binary1Chunk6_check :
    olderRequiredTable04Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk6 olderRequiredTable04Binary1Chunk6_check
def olderRequiredTable04Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 5), (-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8), (1, 15)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable04Binary1Chunk7_check :
    olderRequiredTable04Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk7 olderRequiredTable04Binary1Chunk7_check
def olderRequiredTable04Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 5), (-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderRequiredTable04Binary1Chunk8_check :
    olderRequiredTable04Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False) = true := by decide
theorem olderRequiredTable04Binary1Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary1Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False olderRequiredTable04Binary1Chunk8 olderRequiredTable04Binary1Chunk8_check
def olderRequiredTable04Binary1Certificates : List TableSupportCertificate := olderRequiredTable04Binary1Chunk0 ++ (olderRequiredTable04Binary1Chunk1 ++ (olderRequiredTable04Binary1Chunk2 ++ (olderRequiredTable04Binary1Chunk3 ++ (olderRequiredTable04Binary1Chunk4 ++ (olderRequiredTable04Binary1Chunk5 ++ (olderRequiredTable04Binary1Chunk6 ++ (olderRequiredTable04Binary1Chunk7 ++ (olderRequiredTable04Binary1Chunk8))))))))
theorem olderRequiredTable04Binary1_all_checked : ∀ c ∈ olderRequiredTable04Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False := by
  intro c hc
  simp only [olderRequiredTable04Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary1Chunk0_checked c h0
  · exact olderRequiredTable04Binary1Chunk1_checked c h1
  · exact olderRequiredTable04Binary1Chunk2_checked c h2
  · exact olderRequiredTable04Binary1Chunk3_checked c h3
  · exact olderRequiredTable04Binary1Chunk4_checked c h4
  · exact olderRequiredTable04Binary1Chunk5_checked c h5
  · exact olderRequiredTable04Binary1Chunk6_checked c h6
  · exact olderRequiredTable04Binary1Chunk7_checked c h7
  · exact olderRequiredTable04Binary1Chunk8_checked c h8
theorem olderRequiredTable04Binary1_support_list_exact :
    olderRequiredTable04Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary1Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary1_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary1Zeros olderRequiredTable04Binary1False
    olderRequiredTable04Binary1Certificates 6 (by decide) olderRequiredTable04Binary1_all_checked olderRequiredTable04Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 6, 11, 12}
def olderRequiredTable04Binary2False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 8), (1, 15)], [(1, 0), (-1, 2), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩]
theorem olderRequiredTable04Binary2Chunk0_check :
    olderRequiredTable04Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk0 olderRequiredTable04Binary2Chunk0_check
def olderRequiredTable04Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩]
theorem olderRequiredTable04Binary2Chunk1_check :
    olderRequiredTable04Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk1 olderRequiredTable04Binary2Chunk1_check
def olderRequiredTable04Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable04Binary2Chunk2_check :
    olderRequiredTable04Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk2 olderRequiredTable04Binary2Chunk2_check
def olderRequiredTable04Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 2), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable04Binary2Chunk3_check :
    olderRequiredTable04Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk3 olderRequiredTable04Binary2Chunk3_check
def olderRequiredTable04Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩]
theorem olderRequiredTable04Binary2Chunk4_check :
    olderRequiredTable04Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk4 olderRequiredTable04Binary2Chunk4_check
def olderRequiredTable04Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 9), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩]
theorem olderRequiredTable04Binary2Chunk5_check :
    olderRequiredTable04Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk5 olderRequiredTable04Binary2Chunk5_check
def olderRequiredTable04Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 15)], [(-1, 2), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 2), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩]
theorem olderRequiredTable04Binary2Chunk6_check :
    olderRequiredTable04Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk6 olderRequiredTable04Binary2Chunk6_check
def olderRequiredTable04Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 9), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary2Chunk7_check :
    olderRequiredTable04Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk7 olderRequiredTable04Binary2Chunk7_check
def olderRequiredTable04Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary2Chunk8_check :
    olderRequiredTable04Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False) = true := by decide
theorem olderRequiredTable04Binary2Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary2Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False olderRequiredTable04Binary2Chunk8 olderRequiredTable04Binary2Chunk8_check
def olderRequiredTable04Binary2Certificates : List TableSupportCertificate := olderRequiredTable04Binary2Chunk0 ++ (olderRequiredTable04Binary2Chunk1 ++ (olderRequiredTable04Binary2Chunk2 ++ (olderRequiredTable04Binary2Chunk3 ++ (olderRequiredTable04Binary2Chunk4 ++ (olderRequiredTable04Binary2Chunk5 ++ (olderRequiredTable04Binary2Chunk6 ++ (olderRequiredTable04Binary2Chunk7 ++ (olderRequiredTable04Binary2Chunk8))))))))
theorem olderRequiredTable04Binary2_all_checked : ∀ c ∈ olderRequiredTable04Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False := by
  intro c hc
  simp only [olderRequiredTable04Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary2Chunk0_checked c h0
  · exact olderRequiredTable04Binary2Chunk1_checked c h1
  · exact olderRequiredTable04Binary2Chunk2_checked c h2
  · exact olderRequiredTable04Binary2Chunk3_checked c h3
  · exact olderRequiredTable04Binary2Chunk4_checked c h4
  · exact olderRequiredTable04Binary2Chunk5_checked c h5
  · exact olderRequiredTable04Binary2Chunk6_checked c h6
  · exact olderRequiredTable04Binary2Chunk7_checked c h7
  · exact olderRequiredTable04Binary2Chunk8_checked c h8
theorem olderRequiredTable04Binary2_support_list_exact :
    olderRequiredTable04Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary2Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary2_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary2Zeros olderRequiredTable04Binary2False
    olderRequiredTable04Binary2Certificates 6 (by decide) olderRequiredTable04Binary2_all_checked olderRequiredTable04Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 7, 10, 13}
def olderRequiredTable04Binary3False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 8)], [(1, 5), (-1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 8)], [(1, 5), (-1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk0_check :
    olderRequiredTable04Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk0 olderRequiredTable04Binary3Chunk0_check
def olderRequiredTable04Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 8)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 9)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk1_check :
    olderRequiredTable04Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk1 olderRequiredTable04Binary3Chunk1_check
def olderRequiredTable04Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 9)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 9)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk2_check :
    olderRequiredTable04Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk2 olderRequiredTable04Binary3Chunk2_check
def olderRequiredTable04Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 8), (1, 15)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(2, 1), (-1, 3), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 5), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk3_check :
    olderRequiredTable04Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk3 olderRequiredTable04Binary3Chunk3_check
def olderRequiredTable04Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 8), (1, 14)], [(2, 1), (-1, 3), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 3), (-1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 9), (1, 14)], [(1, 3), (-1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 3), (-1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 9)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk4_check :
    olderRequiredTable04Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk4 olderRequiredTable04Binary3Chunk4_check
def olderRequiredTable04Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 8), (1, 14)], [(2, 1), (-1, 3), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 5), (-1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩]
theorem olderRequiredTable04Binary3Chunk5_check :
    olderRequiredTable04Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk5 olderRequiredTable04Binary3Chunk5_check
def olderRequiredTable04Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩]
theorem olderRequiredTable04Binary3Chunk6_check :
    olderRequiredTable04Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk6 olderRequiredTable04Binary3Chunk6_check
def olderRequiredTable04Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(1, 7), (1, 10)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 9), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 3), (-1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩]
theorem olderRequiredTable04Binary3Chunk7_check :
    olderRequiredTable04Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk7 olderRequiredTable04Binary3Chunk7_check
def olderRequiredTable04Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 3), (-1, 7), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderRequiredTable04Binary3Chunk8_check :
    olderRequiredTable04Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False) = true := by decide
theorem olderRequiredTable04Binary3Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary3Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False olderRequiredTable04Binary3Chunk8 olderRequiredTable04Binary3Chunk8_check
def olderRequiredTable04Binary3Certificates : List TableSupportCertificate := olderRequiredTable04Binary3Chunk0 ++ (olderRequiredTable04Binary3Chunk1 ++ (olderRequiredTable04Binary3Chunk2 ++ (olderRequiredTable04Binary3Chunk3 ++ (olderRequiredTable04Binary3Chunk4 ++ (olderRequiredTable04Binary3Chunk5 ++ (olderRequiredTable04Binary3Chunk6 ++ (olderRequiredTable04Binary3Chunk7 ++ (olderRequiredTable04Binary3Chunk8))))))))
theorem olderRequiredTable04Binary3_all_checked : ∀ c ∈ olderRequiredTable04Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False := by
  intro c hc
  simp only [olderRequiredTable04Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary3Chunk0_checked c h0
  · exact olderRequiredTable04Binary3Chunk1_checked c h1
  · exact olderRequiredTable04Binary3Chunk2_checked c h2
  · exact olderRequiredTable04Binary3Chunk3_checked c h3
  · exact olderRequiredTable04Binary3Chunk4_checked c h4
  · exact olderRequiredTable04Binary3Chunk5_checked c h5
  · exact olderRequiredTable04Binary3Chunk6_checked c h6
  · exact olderRequiredTable04Binary3Chunk7_checked c h7
  · exact olderRequiredTable04Binary3Chunk8_checked c h8
theorem olderRequiredTable04Binary3_support_list_exact :
    olderRequiredTable04Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary3Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary3_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary3Zeros olderRequiredTable04Binary3False
    olderRequiredTable04Binary3Certificates 6 (by decide) olderRequiredTable04Binary3_all_checked olderRequiredTable04Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 7, 10, 12}
def olderRequiredTable04Binary4False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩]
theorem olderRequiredTable04Binary4Chunk0_check :
    olderRequiredTable04Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk0 olderRequiredTable04Binary4Chunk0_check
def olderRequiredTable04Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary4Chunk1_check :
    olderRequiredTable04Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk1 olderRequiredTable04Binary4Chunk1_check
def olderRequiredTable04Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary4Chunk2_check :
    olderRequiredTable04Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk2 olderRequiredTable04Binary4Chunk2_check
def olderRequiredTable04Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary4Chunk3_check :
    olderRequiredTable04Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk3 olderRequiredTable04Binary4Chunk3_check
def olderRequiredTable04Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderRequiredTable04Binary4Chunk4_check :
    olderRequiredTable04Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk4 olderRequiredTable04Binary4Chunk4_check
def olderRequiredTable04Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 8), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 14)], [(-1, 2), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary4Chunk5_check :
    olderRequiredTable04Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk5 olderRequiredTable04Binary4Chunk5_check
def olderRequiredTable04Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary4Chunk6_check :
    olderRequiredTable04Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk6 olderRequiredTable04Binary4Chunk6_check
def olderRequiredTable04Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary4Chunk7_check :
    olderRequiredTable04Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk7 olderRequiredTable04Binary4Chunk7_check
def olderRequiredTable04Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary4Chunk8_check :
    olderRequiredTable04Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False) = true := by decide
theorem olderRequiredTable04Binary4Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary4Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False olderRequiredTable04Binary4Chunk8 olderRequiredTable04Binary4Chunk8_check
def olderRequiredTable04Binary4Certificates : List TableSupportCertificate := olderRequiredTable04Binary4Chunk0 ++ (olderRequiredTable04Binary4Chunk1 ++ (olderRequiredTable04Binary4Chunk2 ++ (olderRequiredTable04Binary4Chunk3 ++ (olderRequiredTable04Binary4Chunk4 ++ (olderRequiredTable04Binary4Chunk5 ++ (olderRequiredTable04Binary4Chunk6 ++ (olderRequiredTable04Binary4Chunk7 ++ (olderRequiredTable04Binary4Chunk8))))))))
theorem olderRequiredTable04Binary4_all_checked : ∀ c ∈ olderRequiredTable04Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False := by
  intro c hc
  simp only [olderRequiredTable04Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary4Chunk0_checked c h0
  · exact olderRequiredTable04Binary4Chunk1_checked c h1
  · exact olderRequiredTable04Binary4Chunk2_checked c h2
  · exact olderRequiredTable04Binary4Chunk3_checked c h3
  · exact olderRequiredTable04Binary4Chunk4_checked c h4
  · exact olderRequiredTable04Binary4Chunk5_checked c h5
  · exact olderRequiredTable04Binary4Chunk6_checked c h6
  · exact olderRequiredTable04Binary4Chunk7_checked c h7
  · exact olderRequiredTable04Binary4Chunk8_checked c h8
theorem olderRequiredTable04Binary4_support_list_exact :
    olderRequiredTable04Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary4Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary4_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary4Zeros olderRequiredTable04Binary4False
    olderRequiredTable04Binary4Certificates 6 (by decide) olderRequiredTable04Binary4_all_checked olderRequiredTable04Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 6, 11, 13}
def olderRequiredTable04Binary5False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 9), (1, 15)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk0_check :
    olderRequiredTable04Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk0 olderRequiredTable04Binary5Chunk0_check
def olderRequiredTable04Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk1_check :
    olderRequiredTable04Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk1 olderRequiredTable04Binary5Chunk1_check
def olderRequiredTable04Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8), (2, 15)], [(-1, 1), (-1, 4), (2, 6), (2, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(-1, 1), (-1, 3), (1, 4), (1, 6), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk2_check :
    olderRequiredTable04Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk2 olderRequiredTable04Binary5Chunk2_check
def olderRequiredTable04Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 15)], [(-1, 1), (1, 4), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(-1, 1), (-1, 3), (1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 15)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk3_check :
    olderRequiredTable04Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk3 olderRequiredTable04Binary5Chunk3_check
def olderRequiredTable04Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 1), (-1, 3), (1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 4), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 4), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk4_check :
    olderRequiredTable04Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk4 olderRequiredTable04Binary5Chunk4_check
def olderRequiredTable04Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 9), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 9), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 4), (1, 11), (-1, 13)]⟩]
theorem olderRequiredTable04Binary5Chunk5_check :
    olderRequiredTable04Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk5 olderRequiredTable04Binary5Chunk5_check
def olderRequiredTable04Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 15)], [(-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 15)], [(-1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩]
theorem olderRequiredTable04Binary5Chunk6_check :
    olderRequiredTable04Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk6 olderRequiredTable04Binary5Chunk6_check
def olderRequiredTable04Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 15)], [(-1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 15)], [(-1, 3), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderRequiredTable04Binary5Chunk7_check :
    olderRequiredTable04Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk7 olderRequiredTable04Binary5Chunk7_check
def olderRequiredTable04Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 15)], [(-1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderRequiredTable04Binary5Chunk8_check :
    olderRequiredTable04Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False) = true := by decide
theorem olderRequiredTable04Binary5Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary5Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False olderRequiredTable04Binary5Chunk8 olderRequiredTable04Binary5Chunk8_check
def olderRequiredTable04Binary5Certificates : List TableSupportCertificate := olderRequiredTable04Binary5Chunk0 ++ (olderRequiredTable04Binary5Chunk1 ++ (olderRequiredTable04Binary5Chunk2 ++ (olderRequiredTable04Binary5Chunk3 ++ (olderRequiredTable04Binary5Chunk4 ++ (olderRequiredTable04Binary5Chunk5 ++ (olderRequiredTable04Binary5Chunk6 ++ (olderRequiredTable04Binary5Chunk7 ++ (olderRequiredTable04Binary5Chunk8))))))))
theorem olderRequiredTable04Binary5_all_checked : ∀ c ∈ olderRequiredTable04Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False := by
  intro c hc
  simp only [olderRequiredTable04Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary5Chunk0_checked c h0
  · exact olderRequiredTable04Binary5Chunk1_checked c h1
  · exact olderRequiredTable04Binary5Chunk2_checked c h2
  · exact olderRequiredTable04Binary5Chunk3_checked c h3
  · exact olderRequiredTable04Binary5Chunk4_checked c h4
  · exact olderRequiredTable04Binary5Chunk5_checked c h5
  · exact olderRequiredTable04Binary5Chunk6_checked c h6
  · exact olderRequiredTable04Binary5Chunk7_checked c h7
  · exact olderRequiredTable04Binary5Chunk8_checked c h8
theorem olderRequiredTable04Binary5_support_list_exact :
    olderRequiredTable04Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary5Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary5_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary5Zeros olderRequiredTable04Binary5False
    olderRequiredTable04Binary5Certificates 6 (by decide) olderRequiredTable04Binary5_all_checked olderRequiredTable04Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 6, 10, 12}
def olderRequiredTable04Binary6False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 9)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩]
theorem olderRequiredTable04Binary6Chunk0_check :
    olderRequiredTable04Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk0 olderRequiredTable04Binary6Chunk0_check
def olderRequiredTable04Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary6Chunk1_check :
    olderRequiredTable04Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk1 olderRequiredTable04Binary6Chunk1_check
def olderRequiredTable04Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 9)], [(1, 1), (-1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary6Chunk2_check :
    olderRequiredTable04Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk2 olderRequiredTable04Binary6Chunk2_check
def olderRequiredTable04Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable04Binary6Chunk3_check :
    olderRequiredTable04Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk3 olderRequiredTable04Binary6Chunk3_check
def olderRequiredTable04Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 1), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderRequiredTable04Binary6Chunk4_check :
    olderRequiredTable04Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk4 olderRequiredTable04Binary6Chunk4_check
def olderRequiredTable04Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 8), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 8), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 8), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderRequiredTable04Binary6Chunk5_check :
    olderRequiredTable04Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk5 olderRequiredTable04Binary6Chunk5_check
def olderRequiredTable04Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 8)], [(-1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(2, 8), (1, 15)], [(1, 3), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩]
theorem olderRequiredTable04Binary6Chunk6_check :
    olderRequiredTable04Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk6 olderRequiredTable04Binary6Chunk6_check
def olderRequiredTable04Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 8), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 8), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderRequiredTable04Binary6Chunk7_check :
    olderRequiredTable04Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk7 olderRequiredTable04Binary6Chunk7_check
def olderRequiredTable04Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderRequiredTable04Binary6Chunk8_check :
    olderRequiredTable04Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False) = true := by decide
theorem olderRequiredTable04Binary6Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary6Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False olderRequiredTable04Binary6Chunk8 olderRequiredTable04Binary6Chunk8_check
def olderRequiredTable04Binary6Certificates : List TableSupportCertificate := olderRequiredTable04Binary6Chunk0 ++ (olderRequiredTable04Binary6Chunk1 ++ (olderRequiredTable04Binary6Chunk2 ++ (olderRequiredTable04Binary6Chunk3 ++ (olderRequiredTable04Binary6Chunk4 ++ (olderRequiredTable04Binary6Chunk5 ++ (olderRequiredTable04Binary6Chunk6 ++ (olderRequiredTable04Binary6Chunk7 ++ (olderRequiredTable04Binary6Chunk8))))))))
theorem olderRequiredTable04Binary6_all_checked : ∀ c ∈ olderRequiredTable04Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False := by
  intro c hc
  simp only [olderRequiredTable04Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary6Chunk0_checked c h0
  · exact olderRequiredTable04Binary6Chunk1_checked c h1
  · exact olderRequiredTable04Binary6Chunk2_checked c h2
  · exact olderRequiredTable04Binary6Chunk3_checked c h3
  · exact olderRequiredTable04Binary6Chunk4_checked c h4
  · exact olderRequiredTable04Binary6Chunk5_checked c h5
  · exact olderRequiredTable04Binary6Chunk6_checked c h6
  · exact olderRequiredTable04Binary6Chunk7_checked c h7
  · exact olderRequiredTable04Binary6Chunk8_checked c h8
theorem olderRequiredTable04Binary6_support_list_exact :
    olderRequiredTable04Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary6Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary6_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary6Zeros olderRequiredTable04Binary6False
    olderRequiredTable04Binary6Certificates 6 (by decide) olderRequiredTable04Binary6_all_checked olderRequiredTable04Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable04Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 7, 11, 13}
def olderRequiredTable04Binary7False : Finset (Fin 16) := {8, 9, 14, 15}
def olderRequiredTable04Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 8)], [(1, 2), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 8), (1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(-1, 0), (1, 2), (1, 5), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩]
theorem olderRequiredTable04Binary7Chunk0_check :
    olderRequiredTable04Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk0 olderRequiredTable04Binary7Chunk0_check
def olderRequiredTable04Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(2, 15)], [(-1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary7Chunk1_check :
    olderRequiredTable04Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk1 olderRequiredTable04Binary7Chunk1_check
def olderRequiredTable04Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 8), (1, 14)], [(3, 0), (-1, 2), (-3, 5), (1, 7), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary7Chunk2_check :
    olderRequiredTable04Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk2 olderRequiredTable04Binary7Chunk2_check
def olderRequiredTable04Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 0), (1, 2), (-1, 5), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 15)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 9), (1, 15)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 8), (1, 14)], [(2, 0), (-1, 2), (-2, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 2), (-1, 7), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable04Binary7Chunk3_check :
    olderRequiredTable04Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk3 olderRequiredTable04Binary7Chunk3_check
def olderRequiredTable04Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩]
theorem olderRequiredTable04Binary7Chunk4_check :
    olderRequiredTable04Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk4 olderRequiredTable04Binary7Chunk4_check
def olderRequiredTable04Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 2), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(2, 9), (1, 14)], [(2, 0), (-1, 2), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(2, 9), (1, 14)], [(1, 2), (1, 5), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 9), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary7Chunk5_check :
    olderRequiredTable04Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk5_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk5 olderRequiredTable04Binary7Chunk5_check
def olderRequiredTable04Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary7Chunk6_check :
    olderRequiredTable04Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk6_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk6 olderRequiredTable04Binary7Chunk6_check
def olderRequiredTable04Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 9), (1, 15)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary7Chunk7_check :
    olderRequiredTable04Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk7_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk7 olderRequiredTable04Binary7Chunk7_check
def olderRequiredTable04Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable04Binary7Chunk8_check :
    olderRequiredTable04Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False) = true := by decide
theorem olderRequiredTable04Binary7Chunk8_checked : ∀ c ∈ olderRequiredTable04Binary7Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False olderRequiredTable04Binary7Chunk8 olderRequiredTable04Binary7Chunk8_check
def olderRequiredTable04Binary7Certificates : List TableSupportCertificate := olderRequiredTable04Binary7Chunk0 ++ (olderRequiredTable04Binary7Chunk1 ++ (olderRequiredTable04Binary7Chunk2 ++ (olderRequiredTable04Binary7Chunk3 ++ (olderRequiredTable04Binary7Chunk4 ++ (olderRequiredTable04Binary7Chunk5 ++ (olderRequiredTable04Binary7Chunk6 ++ (olderRequiredTable04Binary7Chunk7 ++ (olderRequiredTable04Binary7Chunk8))))))))
theorem olderRequiredTable04Binary7_all_checked : ∀ c ∈ olderRequiredTable04Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False := by
  intro c hc
  simp only [olderRequiredTable04Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable04Binary7Chunk0_checked c h0
  · exact olderRequiredTable04Binary7Chunk1_checked c h1
  · exact olderRequiredTable04Binary7Chunk2_checked c h2
  · exact olderRequiredTable04Binary7Chunk3_checked c h3
  · exact olderRequiredTable04Binary7Chunk4_checked c h4
  · exact olderRequiredTable04Binary7Chunk5_checked c h5
  · exact olderRequiredTable04Binary7Chunk6_checked c h6
  · exact olderRequiredTable04Binary7Chunk7_checked c h7
  · exact olderRequiredTable04Binary7Chunk8_checked c h8
theorem olderRequiredTable04Binary7_support_list_exact :
    olderRequiredTable04Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable04Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable04Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable04Binary7Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable04Binary7_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable04Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable04Binary7Zeros olderRequiredTable04Binary7False
    olderRequiredTable04Binary7Certificates 6 (by decide) olderRequiredTable04Binary7_all_checked olderRequiredTable04Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable04Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable04Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable04_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    7 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable04Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable04Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable04Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he8 he9 he14 he15 hz0 hz2 hz4 hz6 hz10 hz13
  omega
theorem olderRequiredTable04Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary0_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable04Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he8 he15 hz0 hz2 hz4 hz6 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable04Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 15 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he9 he14 he15 hz1 hz3 hz5 hz7 hz11 hz12
  omega
theorem olderRequiredTable04Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary1_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable04Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 2| := by
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he9 he14 hz1 hz3 hz5 hz7 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable04Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he8 he9 he14 he15 hz0 hz2 hz4 hz6 hz11 hz12
  omega
theorem olderRequiredTable04Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable04Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he8 he15 hz0 hz2 hz4 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable04Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 15 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he9 he14 he15 hz1 hz3 hz5 hz7 hz10 hz13
  omega
theorem olderRequiredTable04Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable04Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 1| := by
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he9 he14 hz1 hz3 hz5 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable04Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he14 he15 hz0 hz2 hz7 hz10 hz12
  omega
theorem olderRequiredTable04Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable04Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 6| := by
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz0 hz2 hz7 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable04Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he9 he14 he15 hz1 hz3 hz4 hz6 hz11 hz13
  omega
theorem olderRequiredTable04Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable04Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable04Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he9 he14 hz1 hz3 hz4 hz6 hz10 hz12
  omega
theorem olderRequiredTable04Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable04Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 2| := by
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable04Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he8 he14 hz4 hz6 hz10 hz12
  have ha : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  omega
theorem olderRequiredTable04Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he9 he15 hz0 hz2 hz7 hz11 hz13
  omega
theorem olderRequiredTable04Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable04Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable04Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable04Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 7| := by
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable04Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he9 he15 hz11 hz13
  have ha : q 7 ≤ |q 7| := le_abs_self (q 7)
  omega
theorem olderRequiredTable04Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary0Zeros] at hi
      · simp [olderRequiredTable04Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simp [olderRequiredTable04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
      · simp [olderRequiredTable04Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simp [olderRequiredTable04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
      · simp [olderRequiredTable04Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simp [olderRequiredTable04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary3Zeros] at hi
      · simp [olderRequiredTable04Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simp [olderRequiredTable04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
      · simp [olderRequiredTable04Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simp [olderRequiredTable04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary5Zeros] at hi
      · simp [olderRequiredTable04Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simp [olderRequiredTable04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
      · simp [olderRequiredTable04Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simp [olderRequiredTable04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable04Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable04Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable04Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable04Binary7Zeros] at hi
      · simp [olderRequiredTable04Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true false false true (by decide)
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simp [olderRequiredTable04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable04Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 7
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable04_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable04Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable04Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable04_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate))
    (hw : ∀ a b c, olderRequiredTable04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable04Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable04Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable04SelectedWitness (a b c : Bool) : Bool := olderRequiredTable04Witness a b c
def olderRequiredTable04SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable04Literal a b c s
def olderRequiredTable04SelectedTerms : List (QTerm 4) := olderRequiredTable04Terms
def olderRequiredTable04SelectedQubo : Quadratic 4 := olderRequiredTable04Qubo
theorem olderRequiredTable04Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable04SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable04SelectedLiteral a b c s := by
  exact olderRequiredTable04_literal_correct a b c s
theorem olderRequiredTable04Selected_literal_certificate : TernaryTableCertificate olderRequiredTable04SelectedLiteral olderRequiredTable04Predicate olderRequiredTable04SelectedWitness := olderRequiredTable04_literal_certificate
theorem olderRequiredTable04Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable04SelectedLiteral olderRequiredTable04Predicate olderRequiredTable04SelectedWitness := olderRequiredTable04_unit_cost_certificate
theorem olderRequiredTable04Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable04SelectedQubo)
    (fun x => if olderRequiredTable04Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable04Selected_literal_correct olderRequiredTable04Selected_unit_cost_certificate
theorem olderRequiredTable04Selected_metrics : quboSupportSize olderRequiredTable04SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable04SelectedQubo = 2 ∧
    olderRequiredTable04SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable04SelectedQubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable04_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable04Qubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable04_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable04Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable04Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable04Literal olderRequiredTable04Predicate olderRequiredTable04Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable04Qubo) (fun x => if olderRequiredTable04Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable04Qubo = 7 ∧ quboCoefficientBound olderRequiredTable04Qubo = 2 ∧ olderRequiredTable04Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable04Qubo (tableNonconstantIndex i)) = 11 ∧
    ternaryMinimumOneAuxiliary 111 ∧
    (∀ a b c s, olderRequiredTable04SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable04SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable04SelectedLiteral olderRequiredTable04Predicate olderRequiredTable04SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable04SelectedQubo) (fun x => if olderRequiredTable04Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable04SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable04SelectedQubo = 2 ∧ olderRequiredTable04SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable04SelectedQubo (tableNonconstantIndex i)) = 11 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable04Predicate) →
      (∀ a b c, olderRequiredTable04Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable04Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable04SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable04SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable04SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable04_literal_correct, olderRequiredTable04_literal_certificate, olderRequiredTable04_realizes_unit_cost, olderRequiredTable04_coefficient_metrics.1,
    olderRequiredTable04_coefficient_metrics.2.1, olderRequiredTable04_coefficient_metrics.2.2, olderRequiredTable04_printed_L1, olderRequiredTable04_minimum_one_auxiliary,
    olderRequiredTable04Selected_literal_correct, olderRequiredTable04Selected_literal_certificate, olderRequiredTable04Selected_realizes_unit_cost,
    olderRequiredTable04Selected_metrics.1, olderRequiredTable04Selected_metrics.2.1, olderRequiredTable04Selected_metrics.2.2.1, olderRequiredTable04Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable04_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable04_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable04_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable04_coefficient_metrics.1, olderRequiredTable04Selected_metrics.1, olderRequiredTable04Selected_metrics.2.1, olderRequiredTable04Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
