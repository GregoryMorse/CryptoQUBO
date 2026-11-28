module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable14Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 8, 10, 15}
def olderRequiredTable14Binary0False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 7), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable14Binary0Chunk0_check :
    olderRequiredTable14Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk0 olderRequiredTable14Binary0Chunk0_check
def olderRequiredTable14Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary0Chunk1_check :
    olderRequiredTable14Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk1 olderRequiredTable14Binary0Chunk1_check
def olderRequiredTable14Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 7), (1, 13)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 13)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary0Chunk2_check :
    olderRequiredTable14Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk2 olderRequiredTable14Binary0Chunk2_check
def olderRequiredTable14Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 7), (1, 13)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩]
theorem olderRequiredTable14Binary0Chunk3_check :
    olderRequiredTable14Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk3 olderRequiredTable14Binary0Chunk3_check
def olderRequiredTable14Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary0Chunk4_check :
    olderRequiredTable14Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk4 olderRequiredTable14Binary0Chunk4_check
def olderRequiredTable14Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 13)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩]
theorem olderRequiredTable14Binary0Chunk5_check :
    olderRequiredTable14Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk5 olderRequiredTable14Binary0Chunk5_check
def olderRequiredTable14Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7), (1, 12)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 7), (1, 13)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary0Chunk6_check :
    olderRequiredTable14Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk6 olderRequiredTable14Binary0Chunk6_check
def olderRequiredTable14Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 0), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary0Chunk7_check :
    olderRequiredTable14Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk7 olderRequiredTable14Binary0Chunk7_check
def olderRequiredTable14Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderRequiredTable14Binary0Chunk8_check :
    olderRequiredTable14Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk8 olderRequiredTable14Binary0Chunk8_check
def olderRequiredTable14Binary0Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 13)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 13)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 11), (1, 12)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary0Chunk9_check :
    olderRequiredTable14Binary0Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk9 olderRequiredTable14Binary0Chunk9_check
def olderRequiredTable14Binary0Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 7), (1, 13)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(2, 0), (-1, 10), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11), (1, 12), (1, 13)], [(3, 0), (2, 15)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary0Chunk10_check :
    olderRequiredTable14Binary0Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False) = true := by decide
theorem olderRequiredTable14Binary0Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary0Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False olderRequiredTable14Binary0Chunk10 olderRequiredTable14Binary0Chunk10_check
def olderRequiredTable14Binary0Certificates : List TableSupportCertificate := olderRequiredTable14Binary0Chunk0 ++ (olderRequiredTable14Binary0Chunk1 ++ (olderRequiredTable14Binary0Chunk2 ++ (olderRequiredTable14Binary0Chunk3 ++ (olderRequiredTable14Binary0Chunk4 ++ (olderRequiredTable14Binary0Chunk5 ++ (olderRequiredTable14Binary0Chunk6 ++ (olderRequiredTable14Binary0Chunk7 ++ (olderRequiredTable14Binary0Chunk8 ++ (olderRequiredTable14Binary0Chunk9 ++ (olderRequiredTable14Binary0Chunk10))))))))))
theorem olderRequiredTable14Binary0_all_checked : ∀ c ∈ olderRequiredTable14Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False := by
  intro c hc
  simp only [olderRequiredTable14Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary0Chunk0_checked c h0
  · exact olderRequiredTable14Binary0Chunk1_checked c h1
  · exact olderRequiredTable14Binary0Chunk2_checked c h2
  · exact olderRequiredTable14Binary0Chunk3_checked c h3
  · exact olderRequiredTable14Binary0Chunk4_checked c h4
  · exact olderRequiredTable14Binary0Chunk5_checked c h5
  · exact olderRequiredTable14Binary0Chunk6_checked c h6
  · exact olderRequiredTable14Binary0Chunk7_checked c h7
  · exact olderRequiredTable14Binary0Chunk8_checked c h8
  · exact olderRequiredTable14Binary0Chunk9_checked c h9
  · exact olderRequiredTable14Binary0Chunk10_checked c h10
theorem olderRequiredTable14Binary0_support_list_exact :
    olderRequiredTable14Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary0Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary0_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary0Zeros olderRequiredTable14Binary0False
    olderRequiredTable14Binary0Certificates 5 (by decide) olderRequiredTable14Binary0_all_checked olderRequiredTable14Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 9, 11, 14}
def olderRequiredTable14Binary1False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 13)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 12)], [(1, 1), (-1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6), (1, 13)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk0_check :
    olderRequiredTable14Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk0 olderRequiredTable14Binary1Chunk0_check
def olderRequiredTable14Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 7), (1, 13)], [(-1, 1), (2, 5), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk1_check :
    olderRequiredTable14Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk1 olderRequiredTable14Binary1Chunk1_check
def olderRequiredTable14Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 7), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk2_check :
    olderRequiredTable14Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk2 olderRequiredTable14Binary1Chunk2_check
def olderRequiredTable14Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk3_check :
    olderRequiredTable14Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk3 olderRequiredTable14Binary1Chunk3_check
def olderRequiredTable14Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 12)], [(1, 3), (-1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 13)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7), (1, 12), (1, 13)], [(-1, 1), (2, 5), (1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 12)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩]
theorem olderRequiredTable14Binary1Chunk4_check :
    olderRequiredTable14Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk4 olderRequiredTable14Binary1Chunk4_check
def olderRequiredTable14Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 13)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6), (1, 13)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderRequiredTable14Binary1Chunk5_check :
    olderRequiredTable14Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk5 olderRequiredTable14Binary1Chunk5_check
def olderRequiredTable14Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 7)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6), (1, 13)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 6), (1, 7), (1, 13)], [(-1, 1), (2, 5), (1, 11), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk6_check :
    olderRequiredTable14Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk6 olderRequiredTable14Binary1Chunk6_check
def olderRequiredTable14Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 5), (-1, 9), (1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 13)], [(-1, 3), (1, 5), (1, 9)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 13)], [(-1, 1), (1, 5), (1, 9)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 5), (-1, 9), (1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable14Binary1Chunk7_check :
    olderRequiredTable14Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk7 olderRequiredTable14Binary1Chunk7_check
def olderRequiredTable14Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(-1, 1), (2, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6), (1, 13)], [(1, 3), (-1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6), (1, 13)], [(1, 3), (1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6), (1, 7), (1, 13)], [(-1, 1), (2, 5), (1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6), (1, 7), (1, 13)], [(1, 5), (1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 13)], [(1, 5)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 7), (1, 13)], [(-1, 1), (2, 5), (1, 11)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 13)], [(1, 5)]⟩]
theorem olderRequiredTable14Binary1Chunk8_check :
    olderRequiredTable14Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk8 olderRequiredTable14Binary1Chunk8_check
def olderRequiredTable14Binary1Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 11), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderRequiredTable14Binary1Chunk9_check :
    olderRequiredTable14Binary1Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk9 olderRequiredTable14Binary1Chunk9_check
def olderRequiredTable14Binary1Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6)], [(1, 3), (-1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 7), (1, 12), (1, 13)], [(-1, 1), (2, 5), (1, 11), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩]
theorem olderRequiredTable14Binary1Chunk10_check :
    olderRequiredTable14Binary1Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False) = true := by decide
theorem olderRequiredTable14Binary1Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary1Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False olderRequiredTable14Binary1Chunk10 olderRequiredTable14Binary1Chunk10_check
def olderRequiredTable14Binary1Certificates : List TableSupportCertificate := olderRequiredTable14Binary1Chunk0 ++ (olderRequiredTable14Binary1Chunk1 ++ (olderRequiredTable14Binary1Chunk2 ++ (olderRequiredTable14Binary1Chunk3 ++ (olderRequiredTable14Binary1Chunk4 ++ (olderRequiredTable14Binary1Chunk5 ++ (olderRequiredTable14Binary1Chunk6 ++ (olderRequiredTable14Binary1Chunk7 ++ (olderRequiredTable14Binary1Chunk8 ++ (olderRequiredTable14Binary1Chunk9 ++ (olderRequiredTable14Binary1Chunk10))))))))))
theorem olderRequiredTable14Binary1_all_checked : ∀ c ∈ olderRequiredTable14Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False := by
  intro c hc
  simp only [olderRequiredTable14Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary1Chunk0_checked c h0
  · exact olderRequiredTable14Binary1Chunk1_checked c h1
  · exact olderRequiredTable14Binary1Chunk2_checked c h2
  · exact olderRequiredTable14Binary1Chunk3_checked c h3
  · exact olderRequiredTable14Binary1Chunk4_checked c h4
  · exact olderRequiredTable14Binary1Chunk5_checked c h5
  · exact olderRequiredTable14Binary1Chunk6_checked c h6
  · exact olderRequiredTable14Binary1Chunk7_checked c h7
  · exact olderRequiredTable14Binary1Chunk8_checked c h8
  · exact olderRequiredTable14Binary1Chunk9_checked c h9
  · exact olderRequiredTable14Binary1Chunk10_checked c h10
theorem olderRequiredTable14Binary1_support_list_exact :
    olderRequiredTable14Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary1Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary1_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary1Zeros olderRequiredTable14Binary1False
    olderRequiredTable14Binary1Certificates 5 (by decide) olderRequiredTable14Binary1_all_checked olderRequiredTable14Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 9, 11, 14}
def olderRequiredTable14Binary2False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 13)], [(-1, 2), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 13)], [(-1, 2), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 12)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable14Binary2Chunk0_check :
    olderRequiredTable14Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk0 olderRequiredTable14Binary2Chunk0_check
def olderRequiredTable14Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 7), (2, 12)], [(-1, 0), (2, 4), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary2Chunk1_check :
    olderRequiredTable14Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk1 olderRequiredTable14Binary2Chunk1_check
def olderRequiredTable14Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 7), (2, 12)], [(1, 2), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable14Binary2Chunk2_check :
    olderRequiredTable14Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk2 olderRequiredTable14Binary2Chunk2_check
def olderRequiredTable14Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable14Binary2Chunk3_check :
    olderRequiredTable14Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk3 olderRequiredTable14Binary2Chunk3_check
def olderRequiredTable14Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 12)], [(1, 14)]⟩]
theorem olderRequiredTable14Binary2Chunk4_check :
    olderRequiredTable14Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk4 olderRequiredTable14Binary2Chunk4_check
def olderRequiredTable14Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 4), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩]
theorem olderRequiredTable14Binary2Chunk5_check :
    olderRequiredTable14Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk5 olderRequiredTable14Binary2Chunk5_check
def olderRequiredTable14Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 13)], [(-1, 0), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable14Binary2Chunk6_check :
    olderRequiredTable14Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk6 olderRequiredTable14Binary2Chunk6_check
def olderRequiredTable14Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 13)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 4), (-1, 11), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 4), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary2Chunk7_check :
    olderRequiredTable14Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk7 olderRequiredTable14Binary2Chunk7_check
def olderRequiredTable14Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 12)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 13)], [(-1, 2), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary2Chunk8_check :
    olderRequiredTable14Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk8 olderRequiredTable14Binary2Chunk8_check
def olderRequiredTable14Binary2Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 0), (1, 2), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary2Chunk9_check :
    olderRequiredTable14Binary2Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk9 olderRequiredTable14Binary2Chunk9_check
def olderRequiredTable14Binary2Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(2, 0), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary2Chunk10_check :
    olderRequiredTable14Binary2Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False) = true := by decide
theorem olderRequiredTable14Binary2Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary2Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False olderRequiredTable14Binary2Chunk10 olderRequiredTable14Binary2Chunk10_check
def olderRequiredTable14Binary2Certificates : List TableSupportCertificate := olderRequiredTable14Binary2Chunk0 ++ (olderRequiredTable14Binary2Chunk1 ++ (olderRequiredTable14Binary2Chunk2 ++ (olderRequiredTable14Binary2Chunk3 ++ (olderRequiredTable14Binary2Chunk4 ++ (olderRequiredTable14Binary2Chunk5 ++ (olderRequiredTable14Binary2Chunk6 ++ (olderRequiredTable14Binary2Chunk7 ++ (olderRequiredTable14Binary2Chunk8 ++ (olderRequiredTable14Binary2Chunk9 ++ (olderRequiredTable14Binary2Chunk10))))))))))
theorem olderRequiredTable14Binary2_all_checked : ∀ c ∈ olderRequiredTable14Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False := by
  intro c hc
  simp only [olderRequiredTable14Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary2Chunk0_checked c h0
  · exact olderRequiredTable14Binary2Chunk1_checked c h1
  · exact olderRequiredTable14Binary2Chunk2_checked c h2
  · exact olderRequiredTable14Binary2Chunk3_checked c h3
  · exact olderRequiredTable14Binary2Chunk4_checked c h4
  · exact olderRequiredTable14Binary2Chunk5_checked c h5
  · exact olderRequiredTable14Binary2Chunk6_checked c h6
  · exact olderRequiredTable14Binary2Chunk7_checked c h7
  · exact olderRequiredTable14Binary2Chunk8_checked c h8
  · exact olderRequiredTable14Binary2Chunk9_checked c h9
  · exact olderRequiredTable14Binary2Chunk10_checked c h10
theorem olderRequiredTable14Binary2_support_list_exact :
    olderRequiredTable14Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary2Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary2_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary2Zeros olderRequiredTable14Binary2False
    olderRequiredTable14Binary2Certificates 5 (by decide) olderRequiredTable14Binary2_all_checked olderRequiredTable14Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 8, 10, 15}
def olderRequiredTable14Binary3False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 6), (2, 13)], [(-1, 3), (2, 5), (1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 12), (1, 13)], [(-1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(1, 5), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 7)], [(1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk0_check :
    olderRequiredTable14Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk0 olderRequiredTable14Binary3Chunk0_check
def olderRequiredTable14Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (2, 13)], [(-1, 3), (2, 5), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(-2, 1), (1, 3), (2, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 12)], [(-1, 3), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6), (2, 13)], [(-1, 3), (2, 5), (1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk1_check :
    olderRequiredTable14Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk1 olderRequiredTable14Binary3Chunk1_check
def olderRequiredTable14Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 7), (1, 13)], [(1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 7)], [(1, 5), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 13)], [(-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (2, 13)], [(1, 3), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 3), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 7), (1, 13)], [(1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (2, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6), (2, 13)], [(-1, 3), (2, 5), (1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk2_check :
    olderRequiredTable14Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk2 olderRequiredTable14Binary3Chunk2_check
def olderRequiredTable14Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(2, 1), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 3), (-1, 8), (1, 10), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (-1, 8), (1, 10), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk3_check :
    olderRequiredTable14Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk3 olderRequiredTable14Binary3Chunk3_check
def olderRequiredTable14Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 1), (-1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk4_check :
    olderRequiredTable14Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk4 olderRequiredTable14Binary3Chunk4_check
def olderRequiredTable14Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(3, 1), (-1, 3), (-1, 5), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(-2, 1), (1, 5), (2, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6), (1, 13)], [(-1, 1), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 13)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 13)], [(1, 1), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk5_check :
    olderRequiredTable14Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk5 olderRequiredTable14Binary3Chunk5_check
def olderRequiredTable14Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(-1, 3), (1, 5), (1, 10), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 3), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 13)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7)], [(1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 10), (1, 15)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(-2, 1), (1, 5), (3, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(-1, 1), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk6_check :
    olderRequiredTable14Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk6 olderRequiredTable14Binary3Chunk6_check
def olderRequiredTable14Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(-1, 1), (-1, 3), (1, 5), (2, 8), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 13)], [(-1, 1), (1, 5), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 7)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 7)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 13)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 13)], [(1, 1), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 3), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 13)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 5), (1, 15)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 1), (1, 5), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk7_check :
    olderRequiredTable14Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk7 olderRequiredTable14Binary3Chunk7_check
def olderRequiredTable14Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 13)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(-2, 1), (1, 3), (3, 8), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(-1, 5), (2, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(-1, 3), (1, 8), (1, 10), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 13)], [(-1, 1), (1, 3), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩]
theorem olderRequiredTable14Binary3Chunk8_check :
    olderRequiredTable14Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk8 olderRequiredTable14Binary3Chunk8_check
def olderRequiredTable14Binary3Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 13)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 1), (1, 3), (-1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 1), (1, 3), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 3), (-1, 5), (1, 10), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 13)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(-1, 5), (3, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(-1, 3), (3, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 8), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk9_check :
    olderRequiredTable14Binary3Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk9 olderRequiredTable14Binary3Chunk9_check
def olderRequiredTable14Binary3Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (-1, 3), (-1, 5), (2, 8), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(2, 1), (-1, 10), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 13)], [(3, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 13)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(4, 1), (-1, 3), (-1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(3, 1), (-1, 3), (-1, 10), (1, 15)]⟩]
theorem olderRequiredTable14Binary3Chunk10_check :
    olderRequiredTable14Binary3Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False) = true := by decide
theorem olderRequiredTable14Binary3Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary3Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False olderRequiredTable14Binary3Chunk10 olderRequiredTable14Binary3Chunk10_check
def olderRequiredTable14Binary3Certificates : List TableSupportCertificate := olderRequiredTable14Binary3Chunk0 ++ (olderRequiredTable14Binary3Chunk1 ++ (olderRequiredTable14Binary3Chunk2 ++ (olderRequiredTable14Binary3Chunk3 ++ (olderRequiredTable14Binary3Chunk4 ++ (olderRequiredTable14Binary3Chunk5 ++ (olderRequiredTable14Binary3Chunk6 ++ (olderRequiredTable14Binary3Chunk7 ++ (olderRequiredTable14Binary3Chunk8 ++ (olderRequiredTable14Binary3Chunk9 ++ (olderRequiredTable14Binary3Chunk10))))))))))
theorem olderRequiredTable14Binary3_all_checked : ∀ c ∈ olderRequiredTable14Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False := by
  intro c hc
  simp only [olderRequiredTable14Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary3Chunk0_checked c h0
  · exact olderRequiredTable14Binary3Chunk1_checked c h1
  · exact olderRequiredTable14Binary3Chunk2_checked c h2
  · exact olderRequiredTable14Binary3Chunk3_checked c h3
  · exact olderRequiredTable14Binary3Chunk4_checked c h4
  · exact olderRequiredTable14Binary3Chunk5_checked c h5
  · exact olderRequiredTable14Binary3Chunk6_checked c h6
  · exact olderRequiredTable14Binary3Chunk7_checked c h7
  · exact olderRequiredTable14Binary3Chunk8_checked c h8
  · exact olderRequiredTable14Binary3Chunk9_checked c h9
  · exact olderRequiredTable14Binary3Chunk10_checked c h10
theorem olderRequiredTable14Binary3_support_list_exact :
    olderRequiredTable14Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary3Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary3_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary3Zeros olderRequiredTable14Binary3False
    olderRequiredTable14Binary3Certificates 5 (by decide) olderRequiredTable14Binary3_all_checked olderRequiredTable14Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 8, 10, 14}
def olderRequiredTable14Binary4False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 12)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk0_check :
    olderRequiredTable14Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk0 olderRequiredTable14Binary4Chunk0_check
def olderRequiredTable14Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 13)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 12)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk1_check :
    olderRequiredTable14Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk1 olderRequiredTable14Binary4Chunk1_check
def olderRequiredTable14Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩]
theorem olderRequiredTable14Binary4Chunk2_check :
    olderRequiredTable14Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk2 olderRequiredTable14Binary4Chunk2_check
def olderRequiredTable14Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk3_check :
    olderRequiredTable14Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk3 olderRequiredTable14Binary4Chunk3_check
def olderRequiredTable14Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary4Chunk4_check :
    olderRequiredTable14Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk4 olderRequiredTable14Binary4Chunk4_check
def olderRequiredTable14Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 12)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩]
theorem olderRequiredTable14Binary4Chunk5_check :
    olderRequiredTable14Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk5 olderRequiredTable14Binary4Chunk5_check
def olderRequiredTable14Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 12)], [(1, 0), (-1, 2), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 2), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 12)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 12)], [(1, 14)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 12)], [(1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk6_check :
    olderRequiredTable14Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk6 olderRequiredTable14Binary4Chunk6_check
def olderRequiredTable14Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 12)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6), (1, 13)], [(1, 0), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 12)], [(1, 14)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk7_check :
    olderRequiredTable14Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk7 olderRequiredTable14Binary4Chunk7_check
def olderRequiredTable14Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary4Chunk8_check :
    olderRequiredTable14Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk8 olderRequiredTable14Binary4Chunk8_check
def olderRequiredTable14Binary4Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary4Chunk9_check :
    olderRequiredTable14Binary4Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk9 olderRequiredTable14Binary4Chunk9_check
def olderRequiredTable14Binary4Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 10), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable14Binary4Chunk10_check :
    olderRequiredTable14Binary4Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False) = true := by decide
theorem olderRequiredTable14Binary4Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary4Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False olderRequiredTable14Binary4Chunk10 olderRequiredTable14Binary4Chunk10_check
def olderRequiredTable14Binary4Certificates : List TableSupportCertificate := olderRequiredTable14Binary4Chunk0 ++ (olderRequiredTable14Binary4Chunk1 ++ (olderRequiredTable14Binary4Chunk2 ++ (olderRequiredTable14Binary4Chunk3 ++ (olderRequiredTable14Binary4Chunk4 ++ (olderRequiredTable14Binary4Chunk5 ++ (olderRequiredTable14Binary4Chunk6 ++ (olderRequiredTable14Binary4Chunk7 ++ (olderRequiredTable14Binary4Chunk8 ++ (olderRequiredTable14Binary4Chunk9 ++ (olderRequiredTable14Binary4Chunk10))))))))))
theorem olderRequiredTable14Binary4_all_checked : ∀ c ∈ olderRequiredTable14Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False := by
  intro c hc
  simp only [olderRequiredTable14Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary4Chunk0_checked c h0
  · exact olderRequiredTable14Binary4Chunk1_checked c h1
  · exact olderRequiredTable14Binary4Chunk2_checked c h2
  · exact olderRequiredTable14Binary4Chunk3_checked c h3
  · exact olderRequiredTable14Binary4Chunk4_checked c h4
  · exact olderRequiredTable14Binary4Chunk5_checked c h5
  · exact olderRequiredTable14Binary4Chunk6_checked c h6
  · exact olderRequiredTable14Binary4Chunk7_checked c h7
  · exact olderRequiredTable14Binary4Chunk8_checked c h8
  · exact olderRequiredTable14Binary4Chunk9_checked c h9
  · exact olderRequiredTable14Binary4Chunk10_checked c h10
theorem olderRequiredTable14Binary4_support_list_exact :
    olderRequiredTable14Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary4Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary4_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary4Zeros olderRequiredTable14Binary4False
    olderRequiredTable14Binary4Certificates 5 (by decide) olderRequiredTable14Binary4_all_checked olderRequiredTable14Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 9, 11, 15}
def olderRequiredTable14Binary5False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 12), (1, 13)], [(-1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 12)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 13)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 13)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk0_check :
    olderRequiredTable14Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk0 olderRequiredTable14Binary5Chunk0_check
def olderRequiredTable14Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6), (1, 12), (1, 13)], [(-1, 3), (2, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 13)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk1_check :
    olderRequiredTable14Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk1 olderRequiredTable14Binary5Chunk1_check
def olderRequiredTable14Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 13)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 7)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 13)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(-1, 1), (2, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 13)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk2_check :
    olderRequiredTable14Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk2 olderRequiredTable14Binary5Chunk2_check
def olderRequiredTable14Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(-1, 1), (2, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk3_check :
    olderRequiredTable14Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk3 olderRequiredTable14Binary5Chunk3_check
def olderRequiredTable14Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(-1, 3), (2, 4), (1, 15)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 7)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 13)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 1), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩]
theorem olderRequiredTable14Binary5Chunk4_check :
    olderRequiredTable14Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk4 olderRequiredTable14Binary5Chunk4_check
def olderRequiredTable14Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 7)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 13)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩]
theorem olderRequiredTable14Binary5Chunk5_check :
    olderRequiredTable14Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk5 olderRequiredTable14Binary5Chunk5_check
def olderRequiredTable14Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 12)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 13)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 7), (1, 12), (1, 13)], [(1, 1), (1, 4), (-1, 11), (2, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk6_check :
    olderRequiredTable14Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk6 olderRequiredTable14Binary5Chunk6_check
def olderRequiredTable14Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 7)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6), (1, 7), (1, 13)], [(1, 1), (1, 4), (-1, 11), (2, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk7_check :
    olderRequiredTable14Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk7 olderRequiredTable14Binary5Chunk7_check
def olderRequiredTable14Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (2, 4), (-1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 3), (1, 4), (-1, 9)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 12)], [(1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk8_check :
    olderRequiredTable14Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk8 olderRequiredTable14Binary5Chunk8_check
def olderRequiredTable14Binary5Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 13)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 7), (1, 12)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 7), (1, 12)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(2, 4), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 7), (1, 12)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 4), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 1), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (-1, 3), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary5Chunk9_check :
    olderRequiredTable14Binary5Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk9 olderRequiredTable14Binary5Chunk9_check
def olderRequiredTable14Binary5Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (-1, 3), (1, 4), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 7), (1, 12)], [(2, 1), (-1, 11), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 11), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(2, 1), (-1, 9), (1, 15)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 1), (1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary5Chunk10_check :
    olderRequiredTable14Binary5Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False) = true := by decide
theorem olderRequiredTable14Binary5Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary5Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False olderRequiredTable14Binary5Chunk10 olderRequiredTable14Binary5Chunk10_check
def olderRequiredTable14Binary5Certificates : List TableSupportCertificate := olderRequiredTable14Binary5Chunk0 ++ (olderRequiredTable14Binary5Chunk1 ++ (olderRequiredTable14Binary5Chunk2 ++ (olderRequiredTable14Binary5Chunk3 ++ (olderRequiredTable14Binary5Chunk4 ++ (olderRequiredTable14Binary5Chunk5 ++ (olderRequiredTable14Binary5Chunk6 ++ (olderRequiredTable14Binary5Chunk7 ++ (olderRequiredTable14Binary5Chunk8 ++ (olderRequiredTable14Binary5Chunk9 ++ (olderRequiredTable14Binary5Chunk10))))))))))
theorem olderRequiredTable14Binary5_all_checked : ∀ c ∈ olderRequiredTable14Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False := by
  intro c hc
  simp only [olderRequiredTable14Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary5Chunk0_checked c h0
  · exact olderRequiredTable14Binary5Chunk1_checked c h1
  · exact olderRequiredTable14Binary5Chunk2_checked c h2
  · exact olderRequiredTable14Binary5Chunk3_checked c h3
  · exact olderRequiredTable14Binary5Chunk4_checked c h4
  · exact olderRequiredTable14Binary5Chunk5_checked c h5
  · exact olderRequiredTable14Binary5Chunk6_checked c h6
  · exact olderRequiredTable14Binary5Chunk7_checked c h7
  · exact olderRequiredTable14Binary5Chunk8_checked c h8
  · exact olderRequiredTable14Binary5Chunk9_checked c h9
  · exact olderRequiredTable14Binary5Chunk10_checked c h10
theorem olderRequiredTable14Binary5_support_list_exact :
    olderRequiredTable14Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary5Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary5_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary5Zeros olderRequiredTable14Binary5False
    olderRequiredTable14Binary5Certificates 5 (by decide) olderRequiredTable14Binary5_all_checked olderRequiredTable14Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 8, 10, 14}
def olderRequiredTable14Binary6False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 13)], [(1, 1), (-1, 4), (1, 8), (-2, 10), (2, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(2, 6), (1, 13)], [(1, 3), (1, 4), (-1, 10), (2, 14)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 13)], [(1, 1), (-1, 4), (1, 8), (-2, 10), (2, 14)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 12)], [(1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable14Binary6Chunk0_check :
    olderRequiredTable14Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk0 olderRequiredTable14Binary6Chunk0_check
def olderRequiredTable14Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(2, 6), (1, 13)], [(1, 3), (1, 4), (1, 8), (-2, 10), (2, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(2, 6), (1, 13)], [(1, 1), (1, 4), (-1, 10), (2, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary6Chunk1_check :
    olderRequiredTable14Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk1 olderRequiredTable14Binary6Chunk1_check
def olderRequiredTable14Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 12)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩]
theorem olderRequiredTable14Binary6Chunk2_check :
    olderRequiredTable14Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk2 olderRequiredTable14Binary6Chunk2_check
def olderRequiredTable14Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩]
theorem olderRequiredTable14Binary6Chunk3_check :
    olderRequiredTable14Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk3 olderRequiredTable14Binary6Chunk3_check
def olderRequiredTable14Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩]
theorem olderRequiredTable14Binary6Chunk4_check :
    olderRequiredTable14Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk4 olderRequiredTable14Binary6Chunk4_check
def olderRequiredTable14Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 7)], [(1, 3), (1, 4), (-1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 3), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩]
theorem olderRequiredTable14Binary6Chunk5_check :
    olderRequiredTable14Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk5 olderRequiredTable14Binary6Chunk5_check
def olderRequiredTable14Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary6Chunk6_check :
    olderRequiredTable14Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk6 olderRequiredTable14Binary6Chunk6_check
def olderRequiredTable14Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable14Binary6Chunk7_check :
    olderRequiredTable14Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk7 olderRequiredTable14Binary6Chunk7_check
def olderRequiredTable14Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(-1, 1), (1, 3), (2, 4), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary6Chunk8_check :
    olderRequiredTable14Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk8 olderRequiredTable14Binary6Chunk8_check
def olderRequiredTable14Binary6Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 12)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 12)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(2, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable14Binary6Chunk9_check :
    olderRequiredTable14Binary6Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk9 olderRequiredTable14Binary6Chunk9_check
def olderRequiredTable14Binary6Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(2, 1), (-1, 10), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 10), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 1), (-1, 10), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 1), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable14Binary6Chunk10_check :
    olderRequiredTable14Binary6Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False) = true := by decide
theorem olderRequiredTable14Binary6Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary6Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False olderRequiredTable14Binary6Chunk10 olderRequiredTable14Binary6Chunk10_check
def olderRequiredTable14Binary6Certificates : List TableSupportCertificate := olderRequiredTable14Binary6Chunk0 ++ (olderRequiredTable14Binary6Chunk1 ++ (olderRequiredTable14Binary6Chunk2 ++ (olderRequiredTable14Binary6Chunk3 ++ (olderRequiredTable14Binary6Chunk4 ++ (olderRequiredTable14Binary6Chunk5 ++ (olderRequiredTable14Binary6Chunk6 ++ (olderRequiredTable14Binary6Chunk7 ++ (olderRequiredTable14Binary6Chunk8 ++ (olderRequiredTable14Binary6Chunk9 ++ (olderRequiredTable14Binary6Chunk10))))))))))
theorem olderRequiredTable14Binary6_all_checked : ∀ c ∈ olderRequiredTable14Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False := by
  intro c hc
  simp only [olderRequiredTable14Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary6Chunk0_checked c h0
  · exact olderRequiredTable14Binary6Chunk1_checked c h1
  · exact olderRequiredTable14Binary6Chunk2_checked c h2
  · exact olderRequiredTable14Binary6Chunk3_checked c h3
  · exact olderRequiredTable14Binary6Chunk4_checked c h4
  · exact olderRequiredTable14Binary6Chunk5_checked c h5
  · exact olderRequiredTable14Binary6Chunk6_checked c h6
  · exact olderRequiredTable14Binary6Chunk7_checked c h7
  · exact olderRequiredTable14Binary6Chunk8_checked c h8
  · exact olderRequiredTable14Binary6Chunk9_checked c h9
  · exact olderRequiredTable14Binary6Chunk10_checked c h10
theorem olderRequiredTable14Binary6_support_list_exact :
    olderRequiredTable14Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary6Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary6_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary6Zeros olderRequiredTable14Binary6False
    olderRequiredTable14Binary6Certificates 5 (by decide) olderRequiredTable14Binary6_all_checked olderRequiredTable14Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable14Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 9, 11, 15}
def olderRequiredTable14Binary7False : Finset (Fin 16) := {6, 7, 12, 13}
def olderRequiredTable14Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 12)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 7)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 13)], [(-1, 2), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 12)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk0_check :
    olderRequiredTable14Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk0 olderRequiredTable14Binary7Chunk0_check
def olderRequiredTable14Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 12)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 13)], [(1, 15)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk1_check :
    olderRequiredTable14Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk1 olderRequiredTable14Binary7Chunk1_check
def olderRequiredTable14Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 12)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 13)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 7), (1, 13)], [(1, 0), (-1, 11), (2, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 12)], [(2, 0), (-1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 12)], [(1, 0), (-1, 5), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 7), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 13)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 12)], [(1, 0), (-1, 5), (1, 9)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk2_check :
    olderRequiredTable14Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk2 olderRequiredTable14Binary7Chunk2_check
def olderRequiredTable14Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 12)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 13)], [(-1, 2), (1, 5), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 12)], [(1, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk3_check :
    olderRequiredTable14Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk3 olderRequiredTable14Binary7Chunk3_check
def olderRequiredTable14Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 12)], [(1, 0), (-1, 5), (1, 9)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 13)], [(1, 0), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 12)], [(1, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6), (1, 13)], [(1, 0), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary7Chunk4_check :
    olderRequiredTable14Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk4 olderRequiredTable14Binary7Chunk4_check
def olderRequiredTable14Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 13)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 12)], [(1, 9)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(1, 2), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6), (1, 12)], [(2, 0), (1, 5), (-2, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(1, 2), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 12)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(1, 2), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 7), (1, 12)], [(1, 2), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 12)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 2), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 13)], [(1, 0), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk5_check :
    olderRequiredTable14Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk5_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk5 olderRequiredTable14Binary7Chunk5_check
def olderRequiredTable14Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 13)], [(1, 0), (-1, 2), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 13)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 7)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(2, 0), (1, 5), (-1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk6_check :
    olderRequiredTable14Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk6_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk6 olderRequiredTable14Binary7Chunk6_check
def olderRequiredTable14Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (1, 5), (-1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 7), (1, 13)], [(1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 7)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 12)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 13)], [(1, 0), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 13)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable14Binary7Chunk7_check :
    olderRequiredTable14Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk7_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk7 olderRequiredTable14Binary7Chunk7_check
def olderRequiredTable14Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 12)], [(1, 5)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 13)], [(-1, 0), (1, 5), (1, 9)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 13)], [(1, 5)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 6), (1, 12)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary7Chunk8_check :
    olderRequiredTable14Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk8_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk8 olderRequiredTable14Binary7Chunk8_check
def olderRequiredTable14Binary7Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (1, 2), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 12)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(3, 0), (-1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 0), (1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 0), (1, 2), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 12)], [(2, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 12)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 12)], [(1, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary7Chunk9_check :
    olderRequiredTable14Binary7Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk9_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk9 olderRequiredTable14Binary7Chunk9_check
def olderRequiredTable14Binary7Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(3, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(2, 0), (-1, 11), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 12)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(3, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(3, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 12)], [(1, 0)]⟩]
theorem olderRequiredTable14Binary7Chunk10_check :
    olderRequiredTable14Binary7Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False) = true := by decide
theorem olderRequiredTable14Binary7Chunk10_checked : ∀ c ∈ olderRequiredTable14Binary7Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False olderRequiredTable14Binary7Chunk10 olderRequiredTable14Binary7Chunk10_check
def olderRequiredTable14Binary7Certificates : List TableSupportCertificate := olderRequiredTable14Binary7Chunk0 ++ (olderRequiredTable14Binary7Chunk1 ++ (olderRequiredTable14Binary7Chunk2 ++ (olderRequiredTable14Binary7Chunk3 ++ (olderRequiredTable14Binary7Chunk4 ++ (olderRequiredTable14Binary7Chunk5 ++ (olderRequiredTable14Binary7Chunk6 ++ (olderRequiredTable14Binary7Chunk7 ++ (olderRequiredTable14Binary7Chunk8 ++ (olderRequiredTable14Binary7Chunk9 ++ (olderRequiredTable14Binary7Chunk10))))))))))
theorem olderRequiredTable14Binary7_all_checked : ∀ c ∈ olderRequiredTable14Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False := by
  intro c hc
  simp only [olderRequiredTable14Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable14Binary7Chunk0_checked c h0
  · exact olderRequiredTable14Binary7Chunk1_checked c h1
  · exact olderRequiredTable14Binary7Chunk2_checked c h2
  · exact olderRequiredTable14Binary7Chunk3_checked c h3
  · exact olderRequiredTable14Binary7Chunk4_checked c h4
  · exact olderRequiredTable14Binary7Chunk5_checked c h5
  · exact olderRequiredTable14Binary7Chunk6_checked c h6
  · exact olderRequiredTable14Binary7Chunk7_checked c h7
  · exact olderRequiredTable14Binary7Chunk8_checked c h8
  · exact olderRequiredTable14Binary7Chunk9_checked c h9
  · exact olderRequiredTable14Binary7Chunk10_checked c h10
theorem olderRequiredTable14Binary7_support_list_exact :
    olderRequiredTable14Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable14Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable14Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable14Binary7Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable14Binary7_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable14Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable14Binary7Zeros olderRequiredTable14Binary7False
    olderRequiredTable14Binary7Certificates 5 (by decide) olderRequiredTable14Binary7_all_checked olderRequiredTable14Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable14Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable14Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable14_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    6 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable14Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable14Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable14Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  omega
theorem olderRequiredTable14Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable14Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he12 he13 hz1 hz3 hz5 hz9 hz11 hz14
  omega
theorem olderRequiredTable14Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he12 he13 hz1 hz3 hz5 hz9 hz11 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable14Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he10 he11 he12 he13 hz2 hz4 hz9 hz14
  omega
theorem olderRequiredTable14Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he12 hz4 hz14
  have ha : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  omega
theorem olderRequiredTable14Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he12 he13 hz1 hz3 hz5 hz8 hz10 hz15
  omega
theorem olderRequiredTable14Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 1| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he11 he12 hz3 hz8 hz15
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable14Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he12 he13 hz2 hz5 hz8 hz10 hz14
  omega
theorem olderRequiredTable14Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he12 hz2 hz5 hz8 hz10 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable14Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he12 he13 hz1 hz3 hz4 hz9 hz11 hz15
  omega
theorem olderRequiredTable14Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he12 hz3 hz4 hz11 hz15
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable14Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 hz3 hz4 hz8 hz10 hz14
  omega
theorem olderRequiredTable14Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable14Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he12 hz3 hz4 hz8 hz10 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable14Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he13 hz0 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable14Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable14Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable14Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable14Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable14Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he13 hz5 hz15
  have ha : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  omega
theorem required183_abs_fold_member (ls : List Int) (b : Nat) (v : Int)
    (hv : v ∈ ls) : v.natAbs ≤ tableAbsFold ls b := by
  induction ls generalizing b with
  | nil => simp at hv
  | cons w ws ih =>
    change v.natAbs ≤ tableAbsFold ws (max b w.natAbs)
    rcases List.mem_cons.mp hv with rfl | hv
    · exact Nat.le_trans (Nat.le_max_right b v.natAbs) (table_abs_fold_ge ws _)
    · exact ih _ hv
theorem required183_vector_coefficient_bound (q : Quadratic 4) (i : Fin 10) :
    |fixedTableQuadraticVector q (tableNonconstantIndex i)| ≤ (quboCoefficientBound q : Int) := by
  have hm : fixedTableQuadraticVector q (tableNonconstantIndex i) ∈ quboNonconstantCoefficients q := by
    fin_cases i <;> simp [fixedTableQuadraticVector, tableNonconstantIndex, quboNonconstantCoefficients, List.ofFn_succ, List.ofFn_zero]
  have h := required183_abs_fold_member (quboNonconstantCoefficients q) 0 _ hm
  change _ ≤ quboCoefficientBound q at h
  have hc := Int.ofNat_le.mpr h
  simpa only [Int.natCast_natAbs] using hc
theorem olderRequiredTable14Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
    )
  exact h
theorem olderRequiredTable14Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simp [olderRequiredTable14Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary0False] at hi
      · simp [olderRequiredTable14Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
    )
  exact h
theorem olderRequiredTable14Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simp [olderRequiredTable14Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary1False] at hi
      · simp [olderRequiredTable14Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
    )
  exact h
theorem olderRequiredTable14Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simp [olderRequiredTable14Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary2False] at hi
      · simp [olderRequiredTable14Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
    )
  exact h
theorem olderRequiredTable14Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simp [olderRequiredTable14Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary3False] at hi
      · simp [olderRequiredTable14Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 1
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
    )
  exact h
theorem olderRequiredTable14Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simp [olderRequiredTable14Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary4False] at hi
      · simp [olderRequiredTable14Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
    )
  exact h
theorem olderRequiredTable14Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simp [olderRequiredTable14Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary5False] at hi
      · simp [olderRequiredTable14Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 0
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
    )
  exact h
theorem olderRequiredTable14Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simp [olderRequiredTable14Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable14Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary6False] at hi
      · simp [olderRequiredTable14Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable14Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
    )
  exact h
theorem olderRequiredTable14Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable14Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simp [olderRequiredTable14Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc false true true true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable14Predicate henc true true false true (by decide)
      · simp [olderRequiredTable14Binary7False] at hi
      · simp [olderRequiredTable14Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable14_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable14Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable14Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable14_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate))
    (hw : ∀ a b c, olderRequiredTable14Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable14Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable14Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable14SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness true false false a b
def olderRequiredTable14SelectedLiteral (a b c s : Bool) : Int := 2 * bit b - bit a * bit b + 2 * bit a * bit s - bit b * bit c - 2 * bit b * bit s + 2 * bit c * bit s
def olderRequiredTable14SelectedTerms : List (QTerm 4) := [.linear 2 1, .product (-1) 0 1, .product 2 0 3, .product (-1) 1 2, .product (-2) 1 3, .product 2 2 3]
def olderRequiredTable14SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable14SelectedTerms
theorem olderRequiredTable14Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable14SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable14SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable14Selected_literal_certificate : TernaryTableCertificate olderRequiredTable14SelectedLiteral olderRequiredTable14Predicate olderRequiredTable14SelectedWitness := by decide
theorem olderRequiredTable14Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable14SelectedLiteral olderRequiredTable14Predicate olderRequiredTable14SelectedWitness := by decide
theorem olderRequiredTable14Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable14SelectedQubo)
    (fun x => if olderRequiredTable14Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable14Selected_literal_correct olderRequiredTable14Selected_unit_cost_certificate
theorem olderRequiredTable14Selected_metrics : quboSupportSize olderRequiredTable14SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable14SelectedQubo = 2 ∧
    olderRequiredTable14SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable14SelectedQubo (tableNonconstantIndex i)) = 10 := by decide
theorem olderRequiredTable14_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable14Qubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable14_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable14Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable14Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable14Literal olderRequiredTable14Predicate olderRequiredTable14Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable14Qubo) (fun x => if olderRequiredTable14Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable14Qubo = 6 ∧ quboCoefficientBound olderRequiredTable14Qubo = 4 ∧ olderRequiredTable14Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable14Qubo (tableNonconstantIndex i)) = 12 ∧
    ternaryMinimumOneAuxiliary 183 ∧
    (∀ a b c s, olderRequiredTable14SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable14SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable14SelectedLiteral olderRequiredTable14Predicate olderRequiredTable14SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable14SelectedQubo) (fun x => if olderRequiredTable14Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable14SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable14SelectedQubo = 2 ∧ olderRequiredTable14SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable14SelectedQubo (tableNonconstantIndex i)) = 10 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable14Predicate) →
      (∀ a b c, olderRequiredTable14Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable14Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable14SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable14SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable14SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable14_literal_correct, olderRequiredTable14_literal_certificate, olderRequiredTable14_realizes_unit_cost, olderRequiredTable14_coefficient_metrics.1,
    olderRequiredTable14_coefficient_metrics.2.1, olderRequiredTable14_coefficient_metrics.2.2, olderRequiredTable14_printed_L1, olderRequiredTable14_minimum_one_auxiliary,
    olderRequiredTable14Selected_literal_correct, olderRequiredTable14Selected_literal_certificate, olderRequiredTable14Selected_realizes_unit_cost,
    olderRequiredTable14Selected_metrics.1, olderRequiredTable14Selected_metrics.2.1, olderRequiredTable14Selected_metrics.2.2.1, olderRequiredTable14Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable14_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable14_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable14_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable14_coefficient_metrics.1, olderRequiredTable14Selected_metrics.1, olderRequiredTable14Selected_metrics.2.1, olderRequiredTable14Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
