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
def olderRequiredTable06Binary0Zeros : Finset (Fin 16) := {0, 2, 6, 8, 10, 13}
def olderRequiredTable06Binary0False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 13)]⟩]
theorem olderRequiredTable06Binary0Chunk0_check :
    olderRequiredTable06Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk0 olderRequiredTable06Binary0Chunk0_check
def olderRequiredTable06Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 5), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 5), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable06Binary0Chunk1_check :
    olderRequiredTable06Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk1 olderRequiredTable06Binary0Chunk1_check
def olderRequiredTable06Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 6), (1, 8), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary0Chunk2_check :
    olderRequiredTable06Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk2 olderRequiredTable06Binary0Chunk2_check
def olderRequiredTable06Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 5), (1, 14)], [(1, 0), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 5), (1, 14)], [(1, 0), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary0Chunk3_check :
    olderRequiredTable06Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk3 olderRequiredTable06Binary0Chunk3_check
def olderRequiredTable06Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary0Chunk4_check :
    olderRequiredTable06Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk4 olderRequiredTable06Binary0Chunk4_check
def olderRequiredTable06Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 5), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 5), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderRequiredTable06Binary0Chunk5_check :
    olderRequiredTable06Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk5 olderRequiredTable06Binary0Chunk5_check
def olderRequiredTable06Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 5), (1, 14)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩]
theorem olderRequiredTable06Binary0Chunk6_check :
    olderRequiredTable06Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk6 olderRequiredTable06Binary0Chunk6_check
def olderRequiredTable06Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 5), (1, 14)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 13)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 5), (1, 14)], [(-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary0Chunk7_check :
    olderRequiredTable06Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk7 olderRequiredTable06Binary0Chunk7_check
def olderRequiredTable06Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary0Chunk8_check :
    olderRequiredTable06Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False) = true := by decide
theorem olderRequiredTable06Binary0Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary0Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False olderRequiredTable06Binary0Chunk8 olderRequiredTable06Binary0Chunk8_check
def olderRequiredTable06Binary0Certificates : List TableSupportCertificate := olderRequiredTable06Binary0Chunk0 ++ (olderRequiredTable06Binary0Chunk1 ++ (olderRequiredTable06Binary0Chunk2 ++ (olderRequiredTable06Binary0Chunk3 ++ (olderRequiredTable06Binary0Chunk4 ++ (olderRequiredTable06Binary0Chunk5 ++ (olderRequiredTable06Binary0Chunk6 ++ (olderRequiredTable06Binary0Chunk7 ++ (olderRequiredTable06Binary0Chunk8))))))))
theorem olderRequiredTable06Binary0_all_checked : ∀ c ∈ olderRequiredTable06Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False := by
  intro c hc
  simp only [olderRequiredTable06Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary0Chunk0_checked c h0
  · exact olderRequiredTable06Binary0Chunk1_checked c h1
  · exact olderRequiredTable06Binary0Chunk2_checked c h2
  · exact olderRequiredTable06Binary0Chunk3_checked c h3
  · exact olderRequiredTable06Binary0Chunk4_checked c h4
  · exact olderRequiredTable06Binary0Chunk5_checked c h5
  · exact olderRequiredTable06Binary0Chunk6_checked c h6
  · exact olderRequiredTable06Binary0Chunk7_checked c h7
  · exact olderRequiredTable06Binary0Chunk8_checked c h8
theorem olderRequiredTable06Binary0_support_list_exact :
    olderRequiredTable06Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary0Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary0_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary0Zeros olderRequiredTable06Binary0False
    olderRequiredTable06Binary0Certificates 6 (by decide) olderRequiredTable06Binary0_all_checked olderRequiredTable06Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary1Zeros : Finset (Fin 16) := {1, 3, 7, 9, 11, 12}
def olderRequiredTable06Binary1False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 4)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary1Chunk0_check :
    olderRequiredTable06Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk0 olderRequiredTable06Binary1Chunk0_check
def olderRequiredTable06Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 5), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩]
theorem olderRequiredTable06Binary1Chunk1_check :
    olderRequiredTable06Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk1 olderRequiredTable06Binary1Chunk1_check
def olderRequiredTable06Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 5), (1, 14)], [(2, 1), (-2, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(2, 1), (-2, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 4), (1, 14)], [(2, 1), (-2, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 5)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary1Chunk2_check :
    olderRequiredTable06Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk2 olderRequiredTable06Binary1Chunk2_check
def olderRequiredTable06Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 4), (1, 15)], [(1, 1), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 3), (-1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable06Binary1Chunk3_check :
    olderRequiredTable06Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk3 olderRequiredTable06Binary1Chunk3_check
def olderRequiredTable06Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary1Chunk4_check :
    olderRequiredTable06Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk4 olderRequiredTable06Binary1Chunk4_check
def olderRequiredTable06Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 14)], [(1, 1), (-2, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 5), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩]
theorem olderRequiredTable06Binary1Chunk5_check :
    olderRequiredTable06Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk5 olderRequiredTable06Binary1Chunk5_check
def olderRequiredTable06Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 9), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 9), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 9), (1, 12)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 5)], [(-1, 3), (1, 7), (1, 9)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary1Chunk6_check :
    olderRequiredTable06Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk6 olderRequiredTable06Binary1Chunk6_check
def olderRequiredTable06Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 7), (1, 9), (-1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 14)], [(2, 1), (-2, 3), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 9), (1, 12)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 5)], [(-1, 3), (1, 7), (1, 9)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary1Chunk7_check :
    olderRequiredTable06Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk7 olderRequiredTable06Binary1Chunk7_check
def olderRequiredTable06Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 15)], [(-1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary1Chunk8_check :
    olderRequiredTable06Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False) = true := by decide
theorem olderRequiredTable06Binary1Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary1Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False olderRequiredTable06Binary1Chunk8 olderRequiredTable06Binary1Chunk8_check
def olderRequiredTable06Binary1Certificates : List TableSupportCertificate := olderRequiredTable06Binary1Chunk0 ++ (olderRequiredTable06Binary1Chunk1 ++ (olderRequiredTable06Binary1Chunk2 ++ (olderRequiredTable06Binary1Chunk3 ++ (olderRequiredTable06Binary1Chunk4 ++ (olderRequiredTable06Binary1Chunk5 ++ (olderRequiredTable06Binary1Chunk6 ++ (olderRequiredTable06Binary1Chunk7 ++ (olderRequiredTable06Binary1Chunk8))))))))
theorem olderRequiredTable06Binary1_all_checked : ∀ c ∈ olderRequiredTable06Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False := by
  intro c hc
  simp only [olderRequiredTable06Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary1Chunk0_checked c h0
  · exact olderRequiredTable06Binary1Chunk1_checked c h1
  · exact olderRequiredTable06Binary1Chunk2_checked c h2
  · exact olderRequiredTable06Binary1Chunk3_checked c h3
  · exact olderRequiredTable06Binary1Chunk4_checked c h4
  · exact olderRequiredTable06Binary1Chunk5_checked c h5
  · exact olderRequiredTable06Binary1Chunk6_checked c h6
  · exact olderRequiredTable06Binary1Chunk7_checked c h7
  · exact olderRequiredTable06Binary1Chunk8_checked c h8
theorem olderRequiredTable06Binary1_support_list_exact :
    olderRequiredTable06Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary1Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary1_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary1Zeros olderRequiredTable06Binary1False
    olderRequiredTable06Binary1Certificates 6 (by decide) olderRequiredTable06Binary1_all_checked olderRequiredTable06Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary2Zeros : Finset (Fin 16) := {0, 2, 6, 9, 11, 12}
def olderRequiredTable06Binary2False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩]
theorem olderRequiredTable06Binary2Chunk0_check :
    olderRequiredTable06Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk0 olderRequiredTable06Binary2Chunk0_check
def olderRequiredTable06Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 4)], [(1, 0), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩]
theorem olderRequiredTable06Binary2Chunk1_check :
    olderRequiredTable06Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk1 olderRequiredTable06Binary2Chunk1_check
def olderRequiredTable06Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary2Chunk2_check :
    olderRequiredTable06Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk2 olderRequiredTable06Binary2Chunk2_check
def olderRequiredTable06Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary2Chunk3_check :
    olderRequiredTable06Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk3 olderRequiredTable06Binary2Chunk3_check
def olderRequiredTable06Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary2Chunk4_check :
    olderRequiredTable06Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk4 olderRequiredTable06Binary2Chunk4_check
def olderRequiredTable06Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩]
theorem olderRequiredTable06Binary2Chunk5_check :
    olderRequiredTable06Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk5 olderRequiredTable06Binary2Chunk5_check
def olderRequiredTable06Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩]
theorem olderRequiredTable06Binary2Chunk6_check :
    olderRequiredTable06Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk6 olderRequiredTable06Binary2Chunk6_check
def olderRequiredTable06Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary2Chunk7_check :
    olderRequiredTable06Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk7 olderRequiredTable06Binary2Chunk7_check
def olderRequiredTable06Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 15)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary2Chunk8_check :
    olderRequiredTable06Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False) = true := by decide
theorem olderRequiredTable06Binary2Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary2Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False olderRequiredTable06Binary2Chunk8 olderRequiredTable06Binary2Chunk8_check
def olderRequiredTable06Binary2Certificates : List TableSupportCertificate := olderRequiredTable06Binary2Chunk0 ++ (olderRequiredTable06Binary2Chunk1 ++ (olderRequiredTable06Binary2Chunk2 ++ (olderRequiredTable06Binary2Chunk3 ++ (olderRequiredTable06Binary2Chunk4 ++ (olderRequiredTable06Binary2Chunk5 ++ (olderRequiredTable06Binary2Chunk6 ++ (olderRequiredTable06Binary2Chunk7 ++ (olderRequiredTable06Binary2Chunk8))))))))
theorem olderRequiredTable06Binary2_all_checked : ∀ c ∈ olderRequiredTable06Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False := by
  intro c hc
  simp only [olderRequiredTable06Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary2Chunk0_checked c h0
  · exact olderRequiredTable06Binary2Chunk1_checked c h1
  · exact olderRequiredTable06Binary2Chunk2_checked c h2
  · exact olderRequiredTable06Binary2Chunk3_checked c h3
  · exact olderRequiredTable06Binary2Chunk4_checked c h4
  · exact olderRequiredTable06Binary2Chunk5_checked c h5
  · exact olderRequiredTable06Binary2Chunk6_checked c h6
  · exact olderRequiredTable06Binary2Chunk7_checked c h7
  · exact olderRequiredTable06Binary2Chunk8_checked c h8
theorem olderRequiredTable06Binary2_support_list_exact :
    olderRequiredTable06Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary2Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary2_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary2Zeros olderRequiredTable06Binary2False
    olderRequiredTable06Binary2Certificates 6 (by decide) olderRequiredTable06Binary2_all_checked olderRequiredTable06Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary3Zeros : Finset (Fin 16) := {1, 3, 7, 8, 10, 13}
def olderRequiredTable06Binary3False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 4), (2, 15)], [(1, 1), (-2, 3), (2, 7), (-1, 8), (2, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable06Binary3Chunk0_check :
    olderRequiredTable06Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk0 olderRequiredTable06Binary3Chunk0_check
def olderRequiredTable06Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 15)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩]
theorem olderRequiredTable06Binary3Chunk1_check :
    olderRequiredTable06Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk1 olderRequiredTable06Binary3Chunk1_check
def olderRequiredTable06Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 15)], [(-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable06Binary3Chunk2_check :
    olderRequiredTable06Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk2 olderRequiredTable06Binary3Chunk2_check
def olderRequiredTable06Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 5)], [(1, 7), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 1), (1, 8), (-1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩]
theorem olderRequiredTable06Binary3Chunk3_check :
    olderRequiredTable06Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk3 olderRequiredTable06Binary3Chunk3_check
def olderRequiredTable06Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩]
theorem olderRequiredTable06Binary3Chunk4_check :
    olderRequiredTable06Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk4 olderRequiredTable06Binary3Chunk4_check
def olderRequiredTable06Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 4)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 4)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 15)], [(1, 1), (-1, 3), (1, 7), (-1, 8), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 4)], [(-1, 1), (1, 8), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩]
theorem olderRequiredTable06Binary3Chunk5_check :
    olderRequiredTable06Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk5 olderRequiredTable06Binary3Chunk5_check
def olderRequiredTable06Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 4)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩]
theorem olderRequiredTable06Binary3Chunk6_check :
    olderRequiredTable06Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk6 olderRequiredTable06Binary3Chunk6_check
def olderRequiredTable06Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 15)], [(1, 7), (-1, 8), (1, 10)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 5), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩]
theorem olderRequiredTable06Binary3Chunk7_check :
    olderRequiredTable06Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk7 olderRequiredTable06Binary3Chunk7_check
def olderRequiredTable06Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(-1, 1), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable06Binary3Chunk8_check :
    olderRequiredTable06Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False) = true := by decide
theorem olderRequiredTable06Binary3Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary3Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False olderRequiredTable06Binary3Chunk8 olderRequiredTable06Binary3Chunk8_check
def olderRequiredTable06Binary3Certificates : List TableSupportCertificate := olderRequiredTable06Binary3Chunk0 ++ (olderRequiredTable06Binary3Chunk1 ++ (olderRequiredTable06Binary3Chunk2 ++ (olderRequiredTable06Binary3Chunk3 ++ (olderRequiredTable06Binary3Chunk4 ++ (olderRequiredTable06Binary3Chunk5 ++ (olderRequiredTable06Binary3Chunk6 ++ (olderRequiredTable06Binary3Chunk7 ++ (olderRequiredTable06Binary3Chunk8))))))))
theorem olderRequiredTable06Binary3_all_checked : ∀ c ∈ olderRequiredTable06Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False := by
  intro c hc
  simp only [olderRequiredTable06Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary3Chunk0_checked c h0
  · exact olderRequiredTable06Binary3Chunk1_checked c h1
  · exact olderRequiredTable06Binary3Chunk2_checked c h2
  · exact olderRequiredTable06Binary3Chunk3_checked c h3
  · exact olderRequiredTable06Binary3Chunk4_checked c h4
  · exact olderRequiredTable06Binary3Chunk5_checked c h5
  · exact olderRequiredTable06Binary3Chunk6_checked c h6
  · exact olderRequiredTable06Binary3Chunk7_checked c h7
  · exact olderRequiredTable06Binary3Chunk8_checked c h8
theorem olderRequiredTable06Binary3_support_list_exact :
    olderRequiredTable06Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary3Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary3_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary3Zeros olderRequiredTable06Binary3False
    olderRequiredTable06Binary3Certificates 6 (by decide) olderRequiredTable06Binary3_all_checked olderRequiredTable06Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary4Zeros : Finset (Fin 16) := {0, 2, 7, 8, 10, 12}
def olderRequiredTable06Binary4False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 4), (1, 15)], [(1, 0), (-1, 2), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary4Chunk0_check :
    olderRequiredTable06Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk0 olderRequiredTable06Binary4Chunk0_check
def olderRequiredTable06Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩]
theorem olderRequiredTable06Binary4Chunk1_check :
    olderRequiredTable06Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk1 olderRequiredTable06Binary4Chunk1_check
def olderRequiredTable06Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary4Chunk2_check :
    olderRequiredTable06Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk2 olderRequiredTable06Binary4Chunk2_check
def olderRequiredTable06Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 5), (1, 14)], [(1, 0), (-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 0), (-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable06Binary4Chunk3_check :
    olderRequiredTable06Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk3 olderRequiredTable06Binary4Chunk3_check
def olderRequiredTable06Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary4Chunk4_check :
    olderRequiredTable06Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk4 olderRequiredTable06Binary4Chunk4_check
def olderRequiredTable06Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 5), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩]
theorem olderRequiredTable06Binary4Chunk5_check :
    olderRequiredTable06Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk5 olderRequiredTable06Binary4Chunk5_check
def olderRequiredTable06Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 4), (1, 15)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 2), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 5), (1, 14)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩]
theorem olderRequiredTable06Binary4Chunk6_check :
    olderRequiredTable06Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk6 olderRequiredTable06Binary4Chunk6_check
def olderRequiredTable06Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 0), (1, 7), (1, 12)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 5), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary4Chunk7_check :
    olderRequiredTable06Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk7 olderRequiredTable06Binary4Chunk7_check
def olderRequiredTable06Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 15)], [(-1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary4Chunk8_check :
    olderRequiredTable06Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False) = true := by decide
theorem olderRequiredTable06Binary4Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary4Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False olderRequiredTable06Binary4Chunk8 olderRequiredTable06Binary4Chunk8_check
def olderRequiredTable06Binary4Certificates : List TableSupportCertificate := olderRequiredTable06Binary4Chunk0 ++ (olderRequiredTable06Binary4Chunk1 ++ (olderRequiredTable06Binary4Chunk2 ++ (olderRequiredTable06Binary4Chunk3 ++ (olderRequiredTable06Binary4Chunk4 ++ (olderRequiredTable06Binary4Chunk5 ++ (olderRequiredTable06Binary4Chunk6 ++ (olderRequiredTable06Binary4Chunk7 ++ (olderRequiredTable06Binary4Chunk8))))))))
theorem olderRequiredTable06Binary4_all_checked : ∀ c ∈ olderRequiredTable06Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False := by
  intro c hc
  simp only [olderRequiredTable06Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary4Chunk0_checked c h0
  · exact olderRequiredTable06Binary4Chunk1_checked c h1
  · exact olderRequiredTable06Binary4Chunk2_checked c h2
  · exact olderRequiredTable06Binary4Chunk3_checked c h3
  · exact olderRequiredTable06Binary4Chunk4_checked c h4
  · exact olderRequiredTable06Binary4Chunk5_checked c h5
  · exact olderRequiredTable06Binary4Chunk6_checked c h6
  · exact olderRequiredTable06Binary4Chunk7_checked c h7
  · exact olderRequiredTable06Binary4Chunk8_checked c h8
theorem olderRequiredTable06Binary4_support_list_exact :
    olderRequiredTable06Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary4Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary4_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary4Zeros olderRequiredTable06Binary4False
    olderRequiredTable06Binary4Certificates 6 (by decide) olderRequiredTable06Binary4_all_checked olderRequiredTable06Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary5Zeros : Finset (Fin 16) := {1, 3, 6, 9, 11, 13}
def olderRequiredTable06Binary5False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 14), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 13)]⟩]
theorem olderRequiredTable06Binary5Chunk0_check :
    olderRequiredTable06Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk0 olderRequiredTable06Binary5Chunk0_check
def olderRequiredTable06Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 15)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 5)], [(1, 3), (-1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 5), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩]
theorem olderRequiredTable06Binary5Chunk1_check :
    olderRequiredTable06Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk1 olderRequiredTable06Binary5Chunk1_check
def olderRequiredTable06Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 5)], [(1, 3), (-1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 5)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary5Chunk2_check :
    olderRequiredTable06Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk2 olderRequiredTable06Binary5Chunk2_check
def olderRequiredTable06Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 5), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary5Chunk3_check :
    olderRequiredTable06Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk3 olderRequiredTable06Binary5Chunk3_check
def olderRequiredTable06Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 4), (1, 5), (1, 15)], [(1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 5)], [(1, 3), (-1, 9), (1, 13)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩]
theorem olderRequiredTable06Binary5Chunk4_check :
    olderRequiredTable06Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk4 olderRequiredTable06Binary5Chunk4_check
def olderRequiredTable06Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 15)], [(-1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderRequiredTable06Binary5Chunk5_check :
    olderRequiredTable06Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk5 olderRequiredTable06Binary5Chunk5_check
def olderRequiredTable06Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(2, 1), (-1, 3), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 4), (1, 14)], [(2, 1), (-1, 3), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 3), (1, 6), (-1, 11), (1, 13)]⟩]
theorem olderRequiredTable06Binary5Chunk6_check :
    olderRequiredTable06Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk6 olderRequiredTable06Binary5Chunk6_check
def olderRequiredTable06Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 5)], [(1, 3), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 14)], [(2, 1), (-1, 3), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 5), (1, 14)], [(-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩]
theorem olderRequiredTable06Binary5Chunk7_check :
    olderRequiredTable06Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk7 olderRequiredTable06Binary5Chunk7_check
def olderRequiredTable06Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary5Chunk8_check :
    olderRequiredTable06Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False) = true := by decide
theorem olderRequiredTable06Binary5Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary5Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False olderRequiredTable06Binary5Chunk8 olderRequiredTable06Binary5Chunk8_check
def olderRequiredTable06Binary5Certificates : List TableSupportCertificate := olderRequiredTable06Binary5Chunk0 ++ (olderRequiredTable06Binary5Chunk1 ++ (olderRequiredTable06Binary5Chunk2 ++ (olderRequiredTable06Binary5Chunk3 ++ (olderRequiredTable06Binary5Chunk4 ++ (olderRequiredTable06Binary5Chunk5 ++ (olderRequiredTable06Binary5Chunk6 ++ (olderRequiredTable06Binary5Chunk7 ++ (olderRequiredTable06Binary5Chunk8))))))))
theorem olderRequiredTable06Binary5_all_checked : ∀ c ∈ olderRequiredTable06Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False := by
  intro c hc
  simp only [olderRequiredTable06Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary5Chunk0_checked c h0
  · exact olderRequiredTable06Binary5Chunk1_checked c h1
  · exact olderRequiredTable06Binary5Chunk2_checked c h2
  · exact olderRequiredTable06Binary5Chunk3_checked c h3
  · exact olderRequiredTable06Binary5Chunk4_checked c h4
  · exact olderRequiredTable06Binary5Chunk5_checked c h5
  · exact olderRequiredTable06Binary5Chunk6_checked c h6
  · exact olderRequiredTable06Binary5Chunk7_checked c h7
  · exact olderRequiredTable06Binary5Chunk8_checked c h8
theorem olderRequiredTable06Binary5_support_list_exact :
    olderRequiredTable06Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary5Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary5_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary5Zeros olderRequiredTable06Binary5False
    olderRequiredTable06Binary5Certificates 6 (by decide) olderRequiredTable06Binary5_all_checked olderRequiredTable06Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary6Zeros : Finset (Fin 16) := {1, 3, 6, 8, 10, 12}
def olderRequiredTable06Binary6False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(2, 4), (1, 15)], [(2, 1), (-1, 3), (1, 6), (-2, 8), (1, 10), (2, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 15)], [(1, 3), (-1, 6), (-2, 8), (1, 10), (2, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(2, 4), (1, 15)], [(1, 3), (1, 6), (-1, 10), (2, 12)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk0_check :
    olderRequiredTable06Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk0 olderRequiredTable06Binary6Chunk0_check
def olderRequiredTable06Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 8), (1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk1_check :
    olderRequiredTable06Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk1 olderRequiredTable06Binary6Chunk1_check
def olderRequiredTable06Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 5)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 5)], [(1, 1), (-1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 8), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(2, 4), (1, 15)], [(2, 1), (-1, 3), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk2_check :
    olderRequiredTable06Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk2 olderRequiredTable06Binary6Chunk2_check
def olderRequiredTable06Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 15)], [(1, 3), (-1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(2, 4), (1, 15)], [(1, 3), (1, 6), (1, 8), (-1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 6), (-1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary6Chunk3_check :
    olderRequiredTable06Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk3 olderRequiredTable06Binary6Chunk3_check
def olderRequiredTable06Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk4_check :
    olderRequiredTable06Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk4 olderRequiredTable06Binary6Chunk4_check
def olderRequiredTable06Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk5_check :
    olderRequiredTable06Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk5 olderRequiredTable06Binary6Chunk5_check
def olderRequiredTable06Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 1), (1, 6), (-1, 10)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩]
theorem olderRequiredTable06Binary6Chunk6_check :
    olderRequiredTable06Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk6 olderRequiredTable06Binary6Chunk6_check
def olderRequiredTable06Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 4), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 4), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 4), (1, 14)], [(-1, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩]
theorem olderRequiredTable06Binary6Chunk7_check :
    olderRequiredTable06Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk7 olderRequiredTable06Binary6Chunk7_check
def olderRequiredTable06Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 8)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable06Binary6Chunk8_check :
    olderRequiredTable06Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False) = true := by decide
theorem olderRequiredTable06Binary6Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary6Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False olderRequiredTable06Binary6Chunk8 olderRequiredTable06Binary6Chunk8_check
def olderRequiredTable06Binary6Certificates : List TableSupportCertificate := olderRequiredTable06Binary6Chunk0 ++ (olderRequiredTable06Binary6Chunk1 ++ (olderRequiredTable06Binary6Chunk2 ++ (olderRequiredTable06Binary6Chunk3 ++ (olderRequiredTable06Binary6Chunk4 ++ (olderRequiredTable06Binary6Chunk5 ++ (olderRequiredTable06Binary6Chunk6 ++ (olderRequiredTable06Binary6Chunk7 ++ (olderRequiredTable06Binary6Chunk8))))))))
theorem olderRequiredTable06Binary6_all_checked : ∀ c ∈ olderRequiredTable06Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False := by
  intro c hc
  simp only [olderRequiredTable06Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary6Chunk0_checked c h0
  · exact olderRequiredTable06Binary6Chunk1_checked c h1
  · exact olderRequiredTable06Binary6Chunk2_checked c h2
  · exact olderRequiredTable06Binary6Chunk3_checked c h3
  · exact olderRequiredTable06Binary6Chunk4_checked c h4
  · exact olderRequiredTable06Binary6Chunk5_checked c h5
  · exact olderRequiredTable06Binary6Chunk6_checked c h6
  · exact olderRequiredTable06Binary6Chunk7_checked c h7
  · exact olderRequiredTable06Binary6Chunk8_checked c h8
theorem olderRequiredTable06Binary6_support_list_exact :
    olderRequiredTable06Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary6Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary6_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary6Zeros olderRequiredTable06Binary6False
    olderRequiredTable06Binary6Certificates 6 (by decide) olderRequiredTable06Binary6_all_checked olderRequiredTable06Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable06Binary7Zeros : Finset (Fin 16) := {0, 2, 7, 9, 11, 13}
def olderRequiredTable06Binary7False : Finset (Fin 16) := {4, 5, 14, 15}
def olderRequiredTable06Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 5)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 4), (1, 14)], [(1, 0), (-1, 2), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 4), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 4), (1, 14)], [(-1, 0), (1, 2), (1, 7), (1, 9), (-1, 11), (1, 13)]⟩]
theorem olderRequiredTable06Binary7Chunk0_check :
    olderRequiredTable06Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk0 olderRequiredTable06Binary7Chunk0_check
def olderRequiredTable06Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 5)], [(1, 2), (-1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(2, 15)], [(-1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩]
theorem olderRequiredTable06Binary7Chunk1_check :
    olderRequiredTable06Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk1 olderRequiredTable06Binary7Chunk1_check
def olderRequiredTable06Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 4), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary7Chunk2_check :
    olderRequiredTable06Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk2 olderRequiredTable06Binary7Chunk2_check
def olderRequiredTable06Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(2, 5), (1, 14)], [(1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 5), (1, 15)], [(1, 0), (-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(2, 5), (1, 14)], [(1, 2), (1, 7), (1, 9), (-1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable06Binary7Chunk3_check :
    olderRequiredTable06Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk3 olderRequiredTable06Binary7Chunk3_check
def olderRequiredTable06Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(2, 5), (1, 14)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary7Chunk4_check :
    olderRequiredTable06Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk4 olderRequiredTable06Binary7Chunk4_check
def olderRequiredTable06Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 4), (1, 14)], [(3, 0), (-1, 2), (1, 7), (-3, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 4), (1, 14)], [(1, 0), (1, 2), (1, 7), (-1, 9), (-1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 15)], [(1, 0), (-1, 2), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩]
theorem olderRequiredTable06Binary7Chunk5_check :
    olderRequiredTable06Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk5_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk5 olderRequiredTable06Binary7Chunk5_check
def olderRequiredTable06Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 4), (1, 14)], [(2, 0), (-1, 2), (1, 7), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 2), (1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩]
theorem olderRequiredTable06Binary7Chunk6_check :
    olderRequiredTable06Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk6_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk6 olderRequiredTable06Binary7Chunk6_check
def olderRequiredTable06Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary7Chunk7_check :
    olderRequiredTable06Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk7_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk7 olderRequiredTable06Binary7Chunk7_check
def olderRequiredTable06Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 0), (-1, 2), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable06Binary7Chunk8_check :
    olderRequiredTable06Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False) = true := by decide
theorem olderRequiredTable06Binary7Chunk8_checked : ∀ c ∈ olderRequiredTable06Binary7Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False olderRequiredTable06Binary7Chunk8 olderRequiredTable06Binary7Chunk8_check
def olderRequiredTable06Binary7Certificates : List TableSupportCertificate := olderRequiredTable06Binary7Chunk0 ++ (olderRequiredTable06Binary7Chunk1 ++ (olderRequiredTable06Binary7Chunk2 ++ (olderRequiredTable06Binary7Chunk3 ++ (olderRequiredTable06Binary7Chunk4 ++ (olderRequiredTable06Binary7Chunk5 ++ (olderRequiredTable06Binary7Chunk6 ++ (olderRequiredTable06Binary7Chunk7 ++ (olderRequiredTable06Binary7Chunk8))))))))
theorem olderRequiredTable06Binary7_all_checked : ∀ c ∈ olderRequiredTable06Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False := by
  intro c hc
  simp only [olderRequiredTable06Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderRequiredTable06Binary7Chunk0_checked c h0
  · exact olderRequiredTable06Binary7Chunk1_checked c h1
  · exact olderRequiredTable06Binary7Chunk2_checked c h2
  · exact olderRequiredTable06Binary7Chunk3_checked c h3
  · exact olderRequiredTable06Binary7Chunk4_checked c h4
  · exact olderRequiredTable06Binary7Chunk5_checked c h5
  · exact olderRequiredTable06Binary7Chunk6_checked c h6
  · exact olderRequiredTable06Binary7Chunk7_checked c h7
  · exact olderRequiredTable06Binary7Chunk8_checked c h8
theorem olderRequiredTable06Binary7_support_list_exact :
    olderRequiredTable06Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem olderRequiredTable06Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 → ∃ c ∈ olderRequiredTable06Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable06Binary7Certificates fixedNimplyRow5SupportList 6
    olderRequiredTable06Binary7_support_list_exact fixedNimplyRow5_coverage_check
theorem olderRequiredTable06Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable06Binary7Zeros olderRequiredTable06Binary7False
    olderRequiredTable06Binary7Certificates 6 (by decide) olderRequiredTable06Binary7_all_checked olderRequiredTable06Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable06Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    7 ≤ quboSupportSize q := by
  have h := olderRequiredTable06Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable06_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    7 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable06Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable06Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable06Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he9 he14 he15 hz0 hz2 hz6 hz8 hz10 hz13
  omega
theorem olderRequiredTable06Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary0_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable06Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he15 hz0 hz2 hz6 hz8 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable06Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 15 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he8 he14 he15 hz1 hz3 hz7 hz9 hz11 hz12
  omega
theorem olderRequiredTable06Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary1_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable06Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 2| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he14 hz1 hz3 hz7 hz9 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable06Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he8 he9 he14 he15 hz0 hz2 hz6 hz11 hz12
  omega
theorem olderRequiredTable06Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable06Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz0 hz2 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable06Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he9 he14 he15 hz1 hz3 hz7 hz8 hz10 hz13
  omega
theorem olderRequiredTable06Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable06Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 1| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable06Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he14 he15 hz0 hz2 hz7 hz8 hz10 hz12
  omega
theorem olderRequiredTable06Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary4_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable06Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 6| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he15 hz0 hz2 hz7 hz8 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable06Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 15 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he14 he15 hz1 hz3 hz6 hz9 hz11 hz13
  omega
theorem olderRequiredTable06Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable06Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he14 hz1 hz3 hz6 hz9 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable06Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he9 he14 hz1 hz3 hz6 hz8 hz10 hz12
  omega
theorem olderRequiredTable06Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable06Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 2| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable06Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he14 hz6 hz8 hz10 hz12
  have ha : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  omega
theorem olderRequiredTable06Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he9 he15 hz0 hz2 hz7 hz11 hz13
  omega
theorem olderRequiredTable06Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable06Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable06Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable06Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable06Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he15 hz7 hz13
  have ha : q 5 ≤ |q 5| := le_abs_self (q 5)
  omega
theorem olderRequiredTable06Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary0Zeros] at hi
      · simp [olderRequiredTable06Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simp [olderRequiredTable06Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
      · simp [olderRequiredTable06Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simp [olderRequiredTable06Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
      · simp [olderRequiredTable06Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simp [olderRequiredTable06Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary3Zeros] at hi
      · simp [olderRequiredTable06Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simp [olderRequiredTable06Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
      · simp [olderRequiredTable06Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simp [olderRequiredTable06Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary5Zeros] at hi
      · simp [olderRequiredTable06Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simp [olderRequiredTable06Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
      · simp [olderRequiredTable06Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simp [olderRequiredTable06Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable06Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable06Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable06Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable06Binary7Zeros] at hi
      · simp [olderRequiredTable06Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc false true false true (by decide)
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simp [olderRequiredTable06Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable06Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 5
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable06_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable06Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable06Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable06_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate))
    (hw : ∀ a b c, olderRequiredTable06Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable06Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable06Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable06SelectedWitness (a b c : Bool) : Bool := olderRequiredTable06Witness a b c
def olderRequiredTable06SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable06Literal a b c s
def olderRequiredTable06SelectedTerms : List (QTerm 4) := olderRequiredTable06Terms
def olderRequiredTable06SelectedQubo : Quadratic 4 := olderRequiredTable06Qubo
theorem olderRequiredTable06Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable06SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable06SelectedLiteral a b c s := by
  exact olderRequiredTable06_literal_correct a b c s
theorem olderRequiredTable06Selected_literal_certificate : TernaryTableCertificate olderRequiredTable06SelectedLiteral olderRequiredTable06Predicate olderRequiredTable06SelectedWitness := olderRequiredTable06_literal_certificate
theorem olderRequiredTable06Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable06SelectedLiteral olderRequiredTable06Predicate olderRequiredTable06SelectedWitness := olderRequiredTable06_unit_cost_certificate
theorem olderRequiredTable06Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable06SelectedQubo)
    (fun x => if olderRequiredTable06Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable06Selected_literal_correct olderRequiredTable06Selected_unit_cost_certificate
theorem olderRequiredTable06Selected_metrics : quboSupportSize olderRequiredTable06SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable06SelectedQubo = 2 ∧
    olderRequiredTable06SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable06SelectedQubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable06_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable06Qubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable06_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable06Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable06Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable06Literal olderRequiredTable06Predicate olderRequiredTable06Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable06Qubo) (fun x => if olderRequiredTable06Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable06Qubo = 7 ∧ quboCoefficientBound olderRequiredTable06Qubo = 2 ∧ olderRequiredTable06Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable06Qubo (tableNonconstantIndex i)) = 11 ∧
    ternaryMinimumOneAuxiliary 123 ∧
    (∀ a b c s, olderRequiredTable06SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable06SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable06SelectedLiteral olderRequiredTable06Predicate olderRequiredTable06SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable06SelectedQubo) (fun x => if olderRequiredTable06Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable06SelectedQubo = 7 ∧ quboCoefficientBound olderRequiredTable06SelectedQubo = 2 ∧ olderRequiredTable06SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable06SelectedQubo (tableNonconstantIndex i)) = 11 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable06Predicate) →
      (∀ a b c, olderRequiredTable06Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable06Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable06SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable06SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable06SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable06_literal_correct, olderRequiredTable06_literal_certificate, olderRequiredTable06_realizes_unit_cost, olderRequiredTable06_coefficient_metrics.1,
    olderRequiredTable06_coefficient_metrics.2.1, olderRequiredTable06_coefficient_metrics.2.2, olderRequiredTable06_printed_L1, olderRequiredTable06_minimum_one_auxiliary,
    olderRequiredTable06Selected_literal_correct, olderRequiredTable06Selected_literal_certificate, olderRequiredTable06Selected_realizes_unit_cost,
    olderRequiredTable06Selected_metrics.1, olderRequiredTable06Selected_metrics.2.1, olderRequiredTable06Selected_metrics.2.2.1, olderRequiredTable06Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable06_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable06_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable06_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable06_coefficient_metrics.1, olderRequiredTable06Selected_metrics.1, olderRequiredTable06Selected_metrics.2.1, olderRequiredTable06Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
