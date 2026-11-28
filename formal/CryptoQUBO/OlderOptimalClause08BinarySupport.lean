module
public import CryptoQUBO.OlderOptimalClause04BinarySupport
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderOptimalClauses
public import CryptoQUBO.TernaryUniversality
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderOptimalClause08Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 6, 8, 10, 13}
def olderOptimalClause08Binary0False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 14)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 13)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 15)], [(1, 13)]⟩]
theorem olderOptimalClause08Binary0Chunk0_check :
    olderOptimalClause08Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk0 olderOptimalClause08Binary0Chunk0_check
def olderOptimalClause08Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 8)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩]
theorem olderOptimalClause08Binary0Chunk1_check :
    olderOptimalClause08Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk1 olderOptimalClause08Binary0Chunk1_check
def olderOptimalClause08Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 1), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 8), (1, 13)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩]
theorem olderOptimalClause08Binary0Chunk2_check :
    olderOptimalClause08Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk2 olderOptimalClause08Binary0Chunk2_check
def olderOptimalClause08Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 8)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩]
theorem olderOptimalClause08Binary0Chunk3_check :
    olderOptimalClause08Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk3 olderOptimalClause08Binary0Chunk3_check
def olderOptimalClause08Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 1), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 4)]⟩]
theorem olderOptimalClause08Binary0Chunk4_check :
    olderOptimalClause08Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk4 olderOptimalClause08Binary0Chunk4_check
def olderOptimalClause08Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 4), (1, 13)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 10)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩]
theorem olderOptimalClause08Binary0Chunk5_check :
    olderOptimalClause08Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk5 olderOptimalClause08Binary0Chunk5_check
def olderOptimalClause08Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 1), (1, 14)], [(1, 2), (1, 13)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 2), (1, 13)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 2), (1, 13)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩]
theorem olderOptimalClause08Binary0Chunk6_check :
    olderOptimalClause08Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk6 olderOptimalClause08Binary0Chunk6_check
def olderOptimalClause08Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 14)], [(-1, 2), (1, 6), (1, 10)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 15)], [(-2, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 1), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 1), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 5), (1, 14)], [(1, 0), (1, 13)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩]
theorem olderOptimalClause08Binary0Chunk7_check :
    olderOptimalClause08Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk7 olderOptimalClause08Binary0Chunk7_check
def olderOptimalClause08Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 15)], [(-2, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 15)], [(-2, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 14)], [(-2, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 5), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 6), (1, 13)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 9), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 5), (1, 9), (1, 14)], [(2, 0), (1, 13)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 15)], [(-2, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 10)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary0Chunk8_check :
    olderOptimalClause08Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False) = true := by decide
theorem olderOptimalClause08Binary0Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary0Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False olderOptimalClause08Binary0Chunk8 olderOptimalClause08Binary0Chunk8_check
def olderOptimalClause08Binary0Certificates : List TableSupportCertificate := olderOptimalClause08Binary0Chunk0 ++ (olderOptimalClause08Binary0Chunk1 ++ (olderOptimalClause08Binary0Chunk2 ++ (olderOptimalClause08Binary0Chunk3 ++ (olderOptimalClause08Binary0Chunk4 ++ (olderOptimalClause08Binary0Chunk5 ++ (olderOptimalClause08Binary0Chunk6 ++ (olderOptimalClause08Binary0Chunk7 ++ (olderOptimalClause08Binary0Chunk8))))))))
theorem olderOptimalClause08Binary0_all_checked : ∀ c ∈ olderOptimalClause08Binary0Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False := by
  intro c hc
  simp only [olderOptimalClause08Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary0Chunk0_checked c h0
  · exact olderOptimalClause08Binary0Chunk1_checked c h1
  · exact olderOptimalClause08Binary0Chunk2_checked c h2
  · exact olderOptimalClause08Binary0Chunk3_checked c h3
  · exact olderOptimalClause08Binary0Chunk4_checked c h4
  · exact olderOptimalClause08Binary0Chunk5_checked c h5
  · exact olderOptimalClause08Binary0Chunk6_checked c h6
  · exact olderOptimalClause08Binary0Chunk7_checked c h7
  · exact olderOptimalClause08Binary0Chunk8_checked c h8
theorem olderOptimalClause08Binary0_support_list_exact :
    olderOptimalClause08Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary0Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary0_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary0Zeros olderOptimalClause08Binary0False
    olderOptimalClause08Binary0Certificates 4 (by decide) olderOptimalClause08Binary0_all_checked olderOptimalClause08Binary0_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary0Zeros] at hi
      · simp [olderOptimalClause08Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simp [olderOptimalClause08Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 7, 9, 11, 12}
def olderOptimalClause08Binary1False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 14)], [(1, 12)]⟩]
theorem olderOptimalClause08Binary1Chunk0_check :
    olderOptimalClause08Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk0 olderOptimalClause08Binary1Chunk0_check
def olderOptimalClause08Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩]
theorem olderOptimalClause08Binary1Chunk1_check :
    olderOptimalClause08Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk1 olderOptimalClause08Binary1Chunk1_check
def olderOptimalClause08Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩]
theorem olderOptimalClause08Binary1Chunk2_check :
    olderOptimalClause08Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk2 olderOptimalClause08Binary1Chunk2_check
def olderOptimalClause08Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 14)], [(1, 1), (-2, 3), (1, 7), (1, 11)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 15)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(1, 5), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary1Chunk3_check :
    olderOptimalClause08Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk3 olderOptimalClause08Binary1Chunk3_check
def olderOptimalClause08Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 7)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(1, 5), (-1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 12)]⟩]
theorem olderOptimalClause08Binary1Chunk4_check :
    olderOptimalClause08Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk4 olderOptimalClause08Binary1Chunk4_check
def olderOptimalClause08Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 14)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 14)], [(1, 1), (-2, 3), (1, 7), (1, 11)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(1, 7), (-1, 9), (1, 12)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩]
theorem olderOptimalClause08Binary1Chunk5_check :
    olderOptimalClause08Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk5 olderOptimalClause08Binary1Chunk5_check
def olderOptimalClause08Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 15)], [(-2, 1), (1, 5), (1, 11), (1, 12)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(1, 1), (-1, 3), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩]
theorem olderOptimalClause08Binary1Chunk6_check :
    olderOptimalClause08Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk6 olderOptimalClause08Binary1Chunk6_check
def olderOptimalClause08Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 15)], [(-1, 3), (1, 7), (1, 11)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 9)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 5), (1, 11)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(1, 7), (-2, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(1, 7), (-1, 11), (1, 12)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 14)], [(-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩]
theorem olderOptimalClause08Binary1Chunk7_check :
    olderOptimalClause08Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk7 olderOptimalClause08Binary1Chunk7_check
def olderOptimalClause08Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 14)], [(-2, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 12)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 12)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(1, 1), (-1, 5), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 14)], [(2, 1), (-2, 3), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(2, 1), (-1, 3), (-1, 9), (1, 11)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 14)], [(2, 1), (-2, 3), (-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(2, 1), (-1, 3), (-1, 5), (1, 7)]⟩]
theorem olderOptimalClause08Binary1Chunk8_check :
    olderOptimalClause08Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False) = true := by decide
theorem olderOptimalClause08Binary1Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary1Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False olderOptimalClause08Binary1Chunk8 olderOptimalClause08Binary1Chunk8_check
def olderOptimalClause08Binary1Certificates : List TableSupportCertificate := olderOptimalClause08Binary1Chunk0 ++ (olderOptimalClause08Binary1Chunk1 ++ (olderOptimalClause08Binary1Chunk2 ++ (olderOptimalClause08Binary1Chunk3 ++ (olderOptimalClause08Binary1Chunk4 ++ (olderOptimalClause08Binary1Chunk5 ++ (olderOptimalClause08Binary1Chunk6 ++ (olderOptimalClause08Binary1Chunk7 ++ (olderOptimalClause08Binary1Chunk8))))))))
theorem olderOptimalClause08Binary1_all_checked : ∀ c ∈ olderOptimalClause08Binary1Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False := by
  intro c hc
  simp only [olderOptimalClause08Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary1Chunk0_checked c h0
  · exact olderOptimalClause08Binary1Chunk1_checked c h1
  · exact olderOptimalClause08Binary1Chunk2_checked c h2
  · exact olderOptimalClause08Binary1Chunk3_checked c h3
  · exact olderOptimalClause08Binary1Chunk4_checked c h4
  · exact olderOptimalClause08Binary1Chunk5_checked c h5
  · exact olderOptimalClause08Binary1Chunk6_checked c h6
  · exact olderOptimalClause08Binary1Chunk7_checked c h7
  · exact olderOptimalClause08Binary1Chunk8_checked c h8
theorem olderOptimalClause08Binary1_support_list_exact :
    olderOptimalClause08Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary1Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary1_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary1Zeros olderOptimalClause08Binary1False
    olderOptimalClause08Binary1Certificates 4 (by decide) olderOptimalClause08Binary1_all_checked olderOptimalClause08Binary1_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simp [olderOptimalClause08Binary1Zeros] at hi
      · simp [olderOptimalClause08Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simp [olderOptimalClause08Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 6, 9, 11, 12}
def olderOptimalClause08Binary2False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 14)], [(1, 12)]⟩]
theorem olderOptimalClause08Binary2Chunk0_check :
    olderOptimalClause08Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk0 olderOptimalClause08Binary2Chunk0_check
def olderOptimalClause08Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩]
theorem olderOptimalClause08Binary2Chunk1_check :
    olderOptimalClause08Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk1 olderOptimalClause08Binary2Chunk1_check
def olderOptimalClause08Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩]
theorem olderOptimalClause08Binary2Chunk2_check :
    olderOptimalClause08Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk2 olderOptimalClause08Binary2Chunk2_check
def olderOptimalClause08Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary2Chunk3_check :
    olderOptimalClause08Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk3 olderOptimalClause08Binary2Chunk3_check
def olderOptimalClause08Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 4)]⟩]
theorem olderOptimalClause08Binary2Chunk4_check :
    olderOptimalClause08Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk4 olderOptimalClause08Binary2Chunk4_check
def olderOptimalClause08Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 4), (1, 11)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩]
theorem olderOptimalClause08Binary2Chunk5_check :
    olderOptimalClause08Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk5 olderOptimalClause08Binary2Chunk5_check
def olderOptimalClause08Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩]
theorem olderOptimalClause08Binary2Chunk6_check :
    olderOptimalClause08Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk6 olderOptimalClause08Binary2Chunk6_check
def olderOptimalClause08Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 2), (1, 11)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 15)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 11)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary2Chunk7_check :
    olderOptimalClause08Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk7 olderOptimalClause08Binary2Chunk7_check
def olderOptimalClause08Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 15)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 3), (1, 14)], [(2, 0), (-1, 9), (1, 11)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (1, 11)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary2Chunk8_check :
    olderOptimalClause08Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False) = true := by decide
theorem olderOptimalClause08Binary2Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary2Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False olderOptimalClause08Binary2Chunk8 olderOptimalClause08Binary2Chunk8_check
def olderOptimalClause08Binary2Certificates : List TableSupportCertificate := olderOptimalClause08Binary2Chunk0 ++ (olderOptimalClause08Binary2Chunk1 ++ (olderOptimalClause08Binary2Chunk2 ++ (olderOptimalClause08Binary2Chunk3 ++ (olderOptimalClause08Binary2Chunk4 ++ (olderOptimalClause08Binary2Chunk5 ++ (olderOptimalClause08Binary2Chunk6 ++ (olderOptimalClause08Binary2Chunk7 ++ (olderOptimalClause08Binary2Chunk8))))))))
theorem olderOptimalClause08Binary2_all_checked : ∀ c ∈ olderOptimalClause08Binary2Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False := by
  intro c hc
  simp only [olderOptimalClause08Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary2Chunk0_checked c h0
  · exact olderOptimalClause08Binary2Chunk1_checked c h1
  · exact olderOptimalClause08Binary2Chunk2_checked c h2
  · exact olderOptimalClause08Binary2Chunk3_checked c h3
  · exact olderOptimalClause08Binary2Chunk4_checked c h4
  · exact olderOptimalClause08Binary2Chunk5_checked c h5
  · exact olderOptimalClause08Binary2Chunk6_checked c h6
  · exact olderOptimalClause08Binary2Chunk7_checked c h7
  · exact olderOptimalClause08Binary2Chunk8_checked c h8
theorem olderOptimalClause08Binary2_support_list_exact :
    olderOptimalClause08Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary2Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary2_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary2Zeros olderOptimalClause08Binary2False
    olderOptimalClause08Binary2Certificates 4 (by decide) olderOptimalClause08Binary2_all_checked olderOptimalClause08Binary2_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simp [olderOptimalClause08Binary2Zeros] at hi
      · simp [olderOptimalClause08Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simp [olderOptimalClause08Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 7, 8, 10, 13}
def olderOptimalClause08Binary3False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 13)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 15)], [(1, 13)]⟩]
theorem olderOptimalClause08Binary3Chunk0_check :
    olderOptimalClause08Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk0 olderOptimalClause08Binary3Chunk0_check
def olderOptimalClause08Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 15)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩]
theorem olderOptimalClause08Binary3Chunk1_check :
    olderOptimalClause08Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk1 olderOptimalClause08Binary3Chunk1_check
def olderOptimalClause08Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(1, 1), (-1, 5), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(1, 1), (-2, 5), (1, 7), (1, 13)]⟩]
theorem olderOptimalClause08Binary3Chunk2_check :
    olderOptimalClause08Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk2 olderOptimalClause08Binary3Chunk2_check
def olderOptimalClause08Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 13)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩]
theorem olderOptimalClause08Binary3Chunk3_check :
    olderOptimalClause08Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk3 olderOptimalClause08Binary3Chunk3_check
def olderOptimalClause08Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 7)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(-1, 1), (1, 8), (1, 13)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩]
theorem olderOptimalClause08Binary3Chunk4_check :
    olderOptimalClause08Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk4 olderOptimalClause08Binary3Chunk4_check
def olderOptimalClause08Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 15)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(-2, 1), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩]
theorem olderOptimalClause08Binary3Chunk5_check :
    olderOptimalClause08Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk5 olderOptimalClause08Binary3Chunk5_check
def olderOptimalClause08Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 8)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(1, 1), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩]
theorem olderOptimalClause08Binary3Chunk6_check :
    olderOptimalClause08Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk6 olderOptimalClause08Binary3Chunk6_check
def olderOptimalClause08Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(-2, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(-2, 5), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 8), (1, 13)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(-1, 5), (1, 8), (1, 13)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩]
theorem olderOptimalClause08Binary3Chunk7_check :
    olderOptimalClause08Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk7 olderOptimalClause08Binary3Chunk7_check
def olderOptimalClause08Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 8)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 15)], [(-2, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 15)], [(-1, 1), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 14)], [(-1, 1), (-1, 3), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 14)], [(-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 15)], [(-1, 1), (1, 7), (1, 13)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(2, 1), (-1, 3), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 14)], [(-1, 3), (1, 7), (1, 10)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(2, 1), (-1, 3), (-1, 5), (1, 7)]⟩]
theorem olderOptimalClause08Binary3Chunk8_check :
    olderOptimalClause08Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False) = true := by decide
theorem olderOptimalClause08Binary3Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary3Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False olderOptimalClause08Binary3Chunk8 olderOptimalClause08Binary3Chunk8_check
def olderOptimalClause08Binary3Certificates : List TableSupportCertificate := olderOptimalClause08Binary3Chunk0 ++ (olderOptimalClause08Binary3Chunk1 ++ (olderOptimalClause08Binary3Chunk2 ++ (olderOptimalClause08Binary3Chunk3 ++ (olderOptimalClause08Binary3Chunk4 ++ (olderOptimalClause08Binary3Chunk5 ++ (olderOptimalClause08Binary3Chunk6 ++ (olderOptimalClause08Binary3Chunk7 ++ (olderOptimalClause08Binary3Chunk8))))))))
theorem olderOptimalClause08Binary3_all_checked : ∀ c ∈ olderOptimalClause08Binary3Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False := by
  intro c hc
  simp only [olderOptimalClause08Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary3Chunk0_checked c h0
  · exact olderOptimalClause08Binary3Chunk1_checked c h1
  · exact olderOptimalClause08Binary3Chunk2_checked c h2
  · exact olderOptimalClause08Binary3Chunk3_checked c h3
  · exact olderOptimalClause08Binary3Chunk4_checked c h4
  · exact olderOptimalClause08Binary3Chunk5_checked c h5
  · exact olderOptimalClause08Binary3Chunk6_checked c h6
  · exact olderOptimalClause08Binary3Chunk7_checked c h7
  · exact olderOptimalClause08Binary3Chunk8_checked c h8
theorem olderOptimalClause08Binary3_support_list_exact :
    olderOptimalClause08Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary3Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary3_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary3Zeros olderOptimalClause08Binary3False
    olderOptimalClause08Binary3Certificates 4 (by decide) olderOptimalClause08Binary3_all_checked olderOptimalClause08Binary3_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary3Zeros] at hi
      · simp [olderOptimalClause08Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simp [olderOptimalClause08Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 7, 8, 10, 12}
def olderOptimalClause08Binary4False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-2, 0), (1, 2), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 14)], [(1, 12)]⟩]
theorem olderOptimalClause08Binary4Chunk0_check :
    olderOptimalClause08Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk0 olderOptimalClause08Binary4Chunk0_check
def olderOptimalClause08Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(-1, 0), (1, 5), (1, 8)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩]
theorem olderOptimalClause08Binary4Chunk1_check :
    olderOptimalClause08Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk1 olderOptimalClause08Binary4Chunk1_check
def olderOptimalClause08Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩]
theorem olderOptimalClause08Binary4Chunk2_check :
    olderOptimalClause08Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk2 olderOptimalClause08Binary4Chunk2_check
def olderOptimalClause08Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 8)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 8)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 8)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩]
theorem olderOptimalClause08Binary4Chunk3_check :
    olderOptimalClause08Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk3 olderOptimalClause08Binary4Chunk3_check
def olderOptimalClause08Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 7)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 15)], [(1, 7)]⟩]
theorem olderOptimalClause08Binary4Chunk4_check :
    olderOptimalClause08Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk4 olderOptimalClause08Binary4Chunk4_check
def olderOptimalClause08Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 5), (1, 10)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 7)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩]
theorem olderOptimalClause08Binary4Chunk5_check :
    olderOptimalClause08Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk5 olderOptimalClause08Binary4Chunk5_check
def olderOptimalClause08Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 2), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩]
theorem olderOptimalClause08Binary4Chunk6_check :
    olderOptimalClause08Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk6 olderOptimalClause08Binary4Chunk6_check
def olderOptimalClause08Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 7), (1, 10)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 2), (1, 7)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 15)], [(-2, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(1, 0), (-1, 5), (1, 7)]⟩]
theorem olderOptimalClause08Binary4Chunk7_check :
    olderOptimalClause08Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk7 olderOptimalClause08Binary4Chunk7_check
def olderOptimalClause08Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 7)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(-2, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 15)], [(-2, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 12)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 12)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 10)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 10)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 10)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 3), (1, 14)], [(2, 0), (-1, 5), (1, 7)]⟩]
theorem olderOptimalClause08Binary4Chunk8_check :
    olderOptimalClause08Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False) = true := by decide
theorem olderOptimalClause08Binary4Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary4Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False olderOptimalClause08Binary4Chunk8 olderOptimalClause08Binary4Chunk8_check
def olderOptimalClause08Binary4Certificates : List TableSupportCertificate := olderOptimalClause08Binary4Chunk0 ++ (olderOptimalClause08Binary4Chunk1 ++ (olderOptimalClause08Binary4Chunk2 ++ (olderOptimalClause08Binary4Chunk3 ++ (olderOptimalClause08Binary4Chunk4 ++ (olderOptimalClause08Binary4Chunk5 ++ (olderOptimalClause08Binary4Chunk6 ++ (olderOptimalClause08Binary4Chunk7 ++ (olderOptimalClause08Binary4Chunk8))))))))
theorem olderOptimalClause08Binary4_all_checked : ∀ c ∈ olderOptimalClause08Binary4Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False := by
  intro c hc
  simp only [olderOptimalClause08Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary4Chunk0_checked c h0
  · exact olderOptimalClause08Binary4Chunk1_checked c h1
  · exact olderOptimalClause08Binary4Chunk2_checked c h2
  · exact olderOptimalClause08Binary4Chunk3_checked c h3
  · exact olderOptimalClause08Binary4Chunk4_checked c h4
  · exact olderOptimalClause08Binary4Chunk5_checked c h5
  · exact olderOptimalClause08Binary4Chunk6_checked c h6
  · exact olderOptimalClause08Binary4Chunk7_checked c h7
  · exact olderOptimalClause08Binary4Chunk8_checked c h8
theorem olderOptimalClause08Binary4_support_list_exact :
    olderOptimalClause08Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary4Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary4_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary4Zeros olderOptimalClause08Binary4False
    olderOptimalClause08Binary4Certificates 4 (by decide) olderOptimalClause08Binary4_all_checked olderOptimalClause08Binary4_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simp [olderOptimalClause08Binary4Zeros] at hi
      · simp [olderOptimalClause08Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simp [olderOptimalClause08Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 6, 9, 11, 13}
def olderOptimalClause08Binary5False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-2, 1), (1, 3), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 13)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 15)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 15)], [(1, 13)]⟩]
theorem olderOptimalClause08Binary5Chunk0_check :
    olderOptimalClause08Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk0 olderOptimalClause08Binary5Chunk0_check
def olderOptimalClause08Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩]
theorem olderOptimalClause08Binary5Chunk1_check :
    olderOptimalClause08Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk1 olderOptimalClause08Binary5Chunk1_check
def olderOptimalClause08Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 1), (1, 4), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(1, 1), (-1, 3), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩]
theorem olderOptimalClause08Binary5Chunk2_check :
    olderOptimalClause08Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk2 olderOptimalClause08Binary5Chunk2_check
def olderOptimalClause08Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 15)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 9)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(1, 3), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary5Chunk3_check :
    olderOptimalClause08Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk3 olderOptimalClause08Binary5Chunk3_check
def olderOptimalClause08Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary5Chunk4_check :
    olderOptimalClause08Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk4 olderOptimalClause08Binary5Chunk4_check
def olderOptimalClause08Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(1, 1), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 3), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(1, 1), (-1, 4), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(1, 4), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩]
theorem olderOptimalClause08Binary5Chunk5_check :
    olderOptimalClause08Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk5 olderOptimalClause08Binary5Chunk5_check
def olderOptimalClause08Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(1, 1), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary5Chunk6_check :
    olderOptimalClause08Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk6 olderOptimalClause08Binary5Chunk6_check
def olderOptimalClause08Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 14)], [(1, 4), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(-1, 3), (1, 4), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 14)], [(1, 4), (-1, 9), (1, 13)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary5Chunk7_check :
    olderOptimalClause08Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk7 olderOptimalClause08Binary5Chunk7_check
def olderOptimalClause08Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 14)], [(2, 1), (-1, 3), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 15)], [(-2, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 14)], [(-1, 1), (-1, 3), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 15)], [(-1, 1), (1, 11), (1, 13)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 15)], [(-1, 1), (1, 6), (1, 13)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 15)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 15)], [(-2, 1), (1, 3), (1, 6), (1, 13)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 14)], [(1, 1), (-1, 3), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(2, 1), (-1, 3), (-1, 9), (1, 11)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 14)], [(-1, 3), (1, 6), (1, 11)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary5Chunk8_check :
    olderOptimalClause08Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False) = true := by decide
theorem olderOptimalClause08Binary5Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary5Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False olderOptimalClause08Binary5Chunk8 olderOptimalClause08Binary5Chunk8_check
def olderOptimalClause08Binary5Certificates : List TableSupportCertificate := olderOptimalClause08Binary5Chunk0 ++ (olderOptimalClause08Binary5Chunk1 ++ (olderOptimalClause08Binary5Chunk2 ++ (olderOptimalClause08Binary5Chunk3 ++ (olderOptimalClause08Binary5Chunk4 ++ (olderOptimalClause08Binary5Chunk5 ++ (olderOptimalClause08Binary5Chunk6 ++ (olderOptimalClause08Binary5Chunk7 ++ (olderOptimalClause08Binary5Chunk8))))))))
theorem olderOptimalClause08Binary5_all_checked : ∀ c ∈ olderOptimalClause08Binary5Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False := by
  intro c hc
  simp only [olderOptimalClause08Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary5Chunk0_checked c h0
  · exact olderOptimalClause08Binary5Chunk1_checked c h1
  · exact olderOptimalClause08Binary5Chunk2_checked c h2
  · exact olderOptimalClause08Binary5Chunk3_checked c h3
  · exact olderOptimalClause08Binary5Chunk4_checked c h4
  · exact olderOptimalClause08Binary5Chunk5_checked c h5
  · exact olderOptimalClause08Binary5Chunk6_checked c h6
  · exact olderOptimalClause08Binary5Chunk7_checked c h7
  · exact olderOptimalClause08Binary5Chunk8_checked c h8
theorem olderOptimalClause08Binary5_support_list_exact :
    olderOptimalClause08Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary5Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary5_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary5Zeros olderOptimalClause08Binary5False
    olderOptimalClause08Binary5Certificates 4 (by decide) olderOptimalClause08Binary5_all_checked olderOptimalClause08Binary5_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary5Zeros] at hi
      · simp [olderOptimalClause08Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simp [olderOptimalClause08Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 6, 8, 10, 12}
def olderOptimalClause08Binary6False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-2, 1), (1, 3), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-2, 1), (1, 3), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 8)]⟩]
theorem olderOptimalClause08Binary6Chunk0_check :
    olderOptimalClause08Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk0 olderOptimalClause08Binary6Chunk0_check
def olderOptimalClause08Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 8)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩]
theorem olderOptimalClause08Binary6Chunk1_check :
    olderOptimalClause08Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk1 olderOptimalClause08Binary6Chunk1_check
def olderOptimalClause08Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 10)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩]
theorem olderOptimalClause08Binary6Chunk2_check :
    olderOptimalClause08Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk2 olderOptimalClause08Binary6Chunk2_check
def olderOptimalClause08Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 8)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 8)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩]
theorem olderOptimalClause08Binary6Chunk3_check :
    olderOptimalClause08Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk3 olderOptimalClause08Binary6Chunk3_check
def olderOptimalClause08Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(1, 6), (-1, 8), (1, 10)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 12)]⟩]
theorem olderOptimalClause08Binary6Chunk4_check :
    olderOptimalClause08Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk4 olderOptimalClause08Binary6Chunk4_check
def olderOptimalClause08Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 14)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 4), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩]
theorem olderOptimalClause08Binary6Chunk5_check :
    olderOptimalClause08Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk5 olderOptimalClause08Binary6Chunk5_check
def olderOptimalClause08Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(1, 1), (-1, 3), (-1, 4), (1, 6), (1, 10)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 1), (-1, 3), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩]
theorem olderOptimalClause08Binary6Chunk6_check :
    olderOptimalClause08Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk6 olderOptimalClause08Binary6Chunk6_check
def olderOptimalClause08Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(-1, 3), (1, 6), (1, 10)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 14)], [(-1, 4), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(-2, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(-1, 4), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(-1, 4), (1, 10), (1, 12)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 10)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary6Chunk7_check :
    olderOptimalClause08Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk7 olderOptimalClause08Binary6Chunk7_check
def olderOptimalClause08Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(-2, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-2, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 14)], [(-2, 1), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 14)], [(-1, 1), (1, 10), (1, 12)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 12)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(1, 10)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 14)], [(-1, 1), (1, 6), (1, 10)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem olderOptimalClause08Binary6Chunk8_check :
    olderOptimalClause08Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False) = true := by decide
theorem olderOptimalClause08Binary6Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary6Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False olderOptimalClause08Binary6Chunk8 olderOptimalClause08Binary6Chunk8_check
def olderOptimalClause08Binary6Certificates : List TableSupportCertificate := olderOptimalClause08Binary6Chunk0 ++ (olderOptimalClause08Binary6Chunk1 ++ (olderOptimalClause08Binary6Chunk2 ++ (olderOptimalClause08Binary6Chunk3 ++ (olderOptimalClause08Binary6Chunk4 ++ (olderOptimalClause08Binary6Chunk5 ++ (olderOptimalClause08Binary6Chunk6 ++ (olderOptimalClause08Binary6Chunk7 ++ (olderOptimalClause08Binary6Chunk8))))))))
theorem olderOptimalClause08Binary6_all_checked : ∀ c ∈ olderOptimalClause08Binary6Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False := by
  intro c hc
  simp only [olderOptimalClause08Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary6Chunk0_checked c h0
  · exact olderOptimalClause08Binary6Chunk1_checked c h1
  · exact olderOptimalClause08Binary6Chunk2_checked c h2
  · exact olderOptimalClause08Binary6Chunk3_checked c h3
  · exact olderOptimalClause08Binary6Chunk4_checked c h4
  · exact olderOptimalClause08Binary6Chunk5_checked c h5
  · exact olderOptimalClause08Binary6Chunk6_checked c h6
  · exact olderOptimalClause08Binary6Chunk7_checked c h7
  · exact olderOptimalClause08Binary6Chunk8_checked c h8
theorem olderOptimalClause08Binary6_support_list_exact :
    olderOptimalClause08Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary6Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary6_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary6Zeros olderOptimalClause08Binary6False
    olderOptimalClause08Binary6Certificates 4 (by decide) olderOptimalClause08Binary6_all_checked olderOptimalClause08Binary6_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simp [olderOptimalClause08Binary6Zeros] at hi
      · simp [olderOptimalClause08Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simp [olderOptimalClause08Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause08Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 7, 9, 11, 13}
def olderOptimalClause08Binary7False : Finset (Fin 16) := {14, 15}
def olderOptimalClause08Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-2, 0), (3, 2), (-1, 7), (-1, 11), (2, 13)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(1, 0), (-1, 7), (-2, 9), (1, 11), (2, 13)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (-1, 11), (2, 13)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (-1, 11), (2, 13)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 13)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 15)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 11)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 14)], [(-1, 0), (2, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 15)], [(1, 13)]⟩]
theorem olderOptimalClause08Binary7Chunk0_check :
    olderOptimalClause08Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk0_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk0 olderOptimalClause08Binary7Chunk0_check
def olderOptimalClause08Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 0), (1, 7), (2, 9), (-1, 11)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(1, 0), (-1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(1, 2), (-1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 14)], [(1, 2), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 7), (2, 9), (-1, 11)]⟩]
theorem olderOptimalClause08Binary7Chunk1_check :
    olderOptimalClause08Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk1_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk1 olderOptimalClause08Binary7Chunk1_check
def olderOptimalClause08Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(1, 0), (-1, 5), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 11)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 14)], [(1, 0), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (2, 9), (-1, 11)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(1, 0), (-1, 5), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 14)], [(1, 0), (-1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 13)]⟩]
theorem olderOptimalClause08Binary7Chunk2_check :
    olderOptimalClause08Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk2_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk2 olderOptimalClause08Binary7Chunk2_check
def olderOptimalClause08Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 7), (1, 9), (-1, 11), (1, 13)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 15)], [(-1, 0), (1, 7), (1, 11)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 15)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 14)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 7), (1, 13)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 5), (1, 7), (2, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 0), (1, 7), (-1, 9)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(1, 5), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary7Chunk3_check :
    olderOptimalClause08Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk3_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk3 olderOptimalClause08Binary7Chunk3_check
def olderOptimalClause08Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 7), (1, 11)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 14)], [(-2, 0), (1, 2), (2, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 7)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 2), (1, 7), (-1, 11)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(1, 0), (1, 7), (-2, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 14)], [(1, 0), (-1, 7), (-2, 9), (1, 11), (2, 13)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 15)], [(1, 7)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 0), (1, 7), (-1, 11)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩]
theorem olderOptimalClause08Binary7Chunk4_check :
    olderOptimalClause08Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk4_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk4 olderOptimalClause08Binary7Chunk4_check
def olderOptimalClause08Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 5), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 9), (1, 13)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 14)], [(2, 5), (-1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 11)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 13)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 15)], [(-1, 0), (1, 7), (1, 9)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 15)], [(1, 7)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(1, 0), (-2, 5), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 14)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(1, 2), (-1, 5), (1, 13)]⟩]
theorem olderOptimalClause08Binary7Chunk5_check :
    olderOptimalClause08Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk5_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk5 olderOptimalClause08Binary7Chunk5_check
def olderOptimalClause08Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(2, 0), (-1, 2), (-2, 5), (1, 7), (1, 11)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 14)], [(1, 2), (-1, 7), (1, 11)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 15)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 0), (1, 7), (-1, 13)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 2), (1, 7), (-1, 11)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 2), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 5), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 14)], [(-1, 0), (1, 2), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(1, 7), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(1, 0), (1, 2), (-1, 5), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 14)], [(1, 0), (1, 2), (-1, 7), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause08Binary7Chunk6_check :
    olderOptimalClause08Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk6_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk6 olderOptimalClause08Binary7Chunk6_check
def olderOptimalClause08Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(1, 0), (-1, 2), (-1, 5), (1, 7), (1, 11)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 0), (1, 2), (-1, 5), (1, 7), (-1, 11)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 14)], [(1, 0), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(1, 0), (-3, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(1, 0), (-1, 5), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 14)], [(1, 0), (-1, 5), (-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 9), (1, 13)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 15)], [(1, 13)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 14)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(1, 0), (-2, 5), (1, 7), (1, 13)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 14)], [(1, 0), (1, 5), (-1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(1, 0), (1, 7), (-1, 9), (1, 11), (-1, 13)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 14)], [(1, 0), (-1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩]
theorem olderOptimalClause08Binary7Chunk7_check :
    olderOptimalClause08Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk7_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk7 olderOptimalClause08Binary7Chunk7_check
def olderOptimalClause08Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 0), (1, 7), (1, 9), (-1, 11), (-1, 13)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(1, 7), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(2, 0), (-1, 5), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 14)], [(2, 0), (-1, 7), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-2, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 3), (1, 15)], [(-1, 0), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 14)], [(-1, 7), (1, 11), (1, 13)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(2, 0), (-2, 5), (1, 7), (-1, 9), (1, 13)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(2, 0), (-1, 5), (-1, 9), (1, 13)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(2, 0), (-2, 5), (1, 7), (-1, 11), (1, 13)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 14)], [(1, 0), (1, 5), (-1, 7), (-1, 9), (1, 11)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 9), (-1, 11)]⟩]
theorem olderOptimalClause08Binary7Chunk8_check :
    olderOptimalClause08Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False) = true := by decide
theorem olderOptimalClause08Binary7Chunk8_checked : ∀ c ∈ olderOptimalClause08Binary7Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False olderOptimalClause08Binary7Chunk8 olderOptimalClause08Binary7Chunk8_check
def olderOptimalClause08Binary7Certificates : List TableSupportCertificate := olderOptimalClause08Binary7Chunk0 ++ (olderOptimalClause08Binary7Chunk1 ++ (olderOptimalClause08Binary7Chunk2 ++ (olderOptimalClause08Binary7Chunk3 ++ (olderOptimalClause08Binary7Chunk4 ++ (olderOptimalClause08Binary7Chunk5 ++ (olderOptimalClause08Binary7Chunk6 ++ (olderOptimalClause08Binary7Chunk7 ++ (olderOptimalClause08Binary7Chunk8))))))))
theorem olderOptimalClause08Binary7_all_checked : ∀ c ∈ olderOptimalClause08Binary7Certificates, c.Checked fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False := by
  intro c hc
  simp only [olderOptimalClause08Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause08Binary7Chunk0_checked c h0
  · exact olderOptimalClause08Binary7Chunk1_checked c h1
  · exact olderOptimalClause08Binary7Chunk2_checked c h2
  · exact olderOptimalClause08Binary7Chunk3_checked c h3
  · exact olderOptimalClause08Binary7Chunk4_checked c h4
  · exact olderOptimalClause08Binary7Chunk5_checked c h5
  · exact olderOptimalClause08Binary7Chunk6_checked c h6
  · exact olderOptimalClause08Binary7Chunk7_checked c h7
  · exact olderOptimalClause08Binary7Chunk8_checked c h8
theorem olderOptimalClause08Binary7_support_list_exact :
    olderOptimalClause08Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause08Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause08Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause08Binary7Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause08Binary7_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause08Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause08Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause08Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause08Binary7Zeros olderOptimalClause08Binary7False
    olderOptimalClause08Binary7Certificates 4 (by decide) olderOptimalClause08Binary7_all_checked olderOptimalClause08Binary7_support_coverage q hn hz hb
  omega
theorem olderOptimalClause08Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause08Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause08Binary7Zeros] at hi
      · simp [olderOptimalClause08Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simp [olderOptimalClause08Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause08Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderOptimalClause08_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    5 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderOptimalClause08Binary0_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary1_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary2_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary3_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary4_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary5_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary6_minimum_qubo_support q henc hw
  · exact olderOptimalClause08Binary7_minimum_qubo_support q henc hw
theorem olderOptimalClause08_source_binary_support_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboSupportSize olderOptimalClause08Qubo ≤ quboSupportSize q := by
  rw [olderOptimalClause08_coefficient_metrics.1]
  exact olderOptimalClause08_source_binary_support_lower_bound fa fb fs q henc hw
theorem olderOptimalClause08_source_binary_magnitude_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate))
    (hw : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboCoefficientBound olderOptimalClause08Qubo ≤ quboCoefficientBound q := by
  rw [olderOptimalClause08_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := olderOptimalClause08_source_binary_support_lower_bound fa fb fs q henc hw
  omega

-- ENTIRE original source row; all source binary substitutions and unrestricted integer competitors.
theorem olderOptimalClause08_full_original_source_row :
    (∀ a b c s, olderOptimalClause08Qubo.eval (ternaryAuxiliaryAssignment a b c s) =
      olderOptimalClause08Literal a b c s) ∧
    TernaryTableCertificate olderOptimalClause08Literal olderOptimalClause08Predicate olderOptimalClause08Witness ∧
    RealizesCost (ternaryTableEnergy olderOptimalClause08Qubo)
      (fun x => if olderOptimalClause08Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    ternaryMinimumOneAuxiliary 127 ∧
    (quboSupportSize olderOptimalClause08Qubo = 5 ∧
      quboCoefficientBound olderOptimalClause08Qubo = 1 ∧ olderOptimalClause08Qubo.constant = 0) ∧
    (∀ (g : Bool → Bool → Bool),
      (∃ fa fb fs, ∀ a b, g a b = ternaryBinaryWitness fa fb fs a b) →
      ∀ q : Quadratic 4,
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause08Predicate) →
      (∀ a b c, olderOptimalClause08Predicate a b c = true →
        q.eval (ternaryAuxiliaryAssignment a b c (g a b)) = 0) →
      quboSupportSize olderOptimalClause08Qubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderOptimalClause08Qubo ≤ quboCoefficientBound q) := by
  refine ⟨olderOptimalClause08_literal_correct, olderOptimalClause08_literal_certificate,
    olderOptimalClause08_realizes_unit_cost, olderOptimalClause08_minimum_one_auxiliary,
    olderOptimalClause08_coefficient_metrics, ?_⟩
  intro g hg q henc hw
  obtain ⟨fa, fb, fs, heq⟩ := hg
  have hw' : ∀ a b c, olderOptimalClause08Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0 := by
    intro a b c hp
    rw [← heq a b]
    exact hw a b c hp
  exact ⟨olderOptimalClause08_source_binary_support_optimal fa fb fs q henc hw',
    olderOptimalClause08_source_binary_magnitude_optimal fa fb fs q henc hw'⟩
end CryptoQUBO
