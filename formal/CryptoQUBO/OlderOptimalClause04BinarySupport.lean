module
public import CryptoQUBO.OlderOptimalClause03BinarySupport
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderOptimalClauses
public import CryptoQUBO.TernaryUniversality
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-five coverage.
def olderOptimalClause04Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 6, 10, 13, 15}
def olderOptimalClause04Binary0False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 9)], [(2, 0), (-1, 2), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary0Chunk0_check :
    olderOptimalClause04Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk0 olderOptimalClause04Binary0Chunk0_check
def olderOptimalClause04Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary0Chunk1_check :
    olderOptimalClause04Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk1 olderOptimalClause04Binary0Chunk1_check
def olderOptimalClause04Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 6), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary0Chunk2_check :
    olderOptimalClause04Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk2 olderOptimalClause04Binary0Chunk2_check
def olderOptimalClause04Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary0Chunk3_check :
    olderOptimalClause04Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk3 olderOptimalClause04Binary0Chunk3_check
def olderOptimalClause04Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 8)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8), (1, 14)], [(-1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 0), (1, 10), (1, 13)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary0Chunk4_check :
    olderOptimalClause04Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk4 olderOptimalClause04Binary0Chunk4_check
def olderOptimalClause04Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 9)], [(2, 0), (-1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 6), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk5_check :
    olderOptimalClause04Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk5 olderOptimalClause04Binary0Chunk5_check
def olderOptimalClause04Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk6_check :
    olderOptimalClause04Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk6 olderOptimalClause04Binary0Chunk6_check
def olderOptimalClause04Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 9)], [(2, 0), (-1, 6), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk7_check :
    olderOptimalClause04Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk7 olderOptimalClause04Binary0Chunk7_check
def olderOptimalClause04Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 9)], [(1, 0), (1, 2), (-1, 6), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk8_check :
    olderOptimalClause04Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk8 olderOptimalClause04Binary0Chunk8_check
def olderOptimalClause04Binary0Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk9_check :
    olderOptimalClause04Binary0Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk9 olderOptimalClause04Binary0Chunk9_check
def olderOptimalClause04Binary0Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary0Chunk10_check :
    olderOptimalClause04Binary0Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False) = true := by decide
theorem olderOptimalClause04Binary0Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary0Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False olderOptimalClause04Binary0Chunk10 olderOptimalClause04Binary0Chunk10_check
def olderOptimalClause04Binary0Certificates : List TableSupportCertificate := olderOptimalClause04Binary0Chunk0 ++ (olderOptimalClause04Binary0Chunk1 ++ (olderOptimalClause04Binary0Chunk2 ++ (olderOptimalClause04Binary0Chunk3 ++ (olderOptimalClause04Binary0Chunk4 ++ (olderOptimalClause04Binary0Chunk5 ++ (olderOptimalClause04Binary0Chunk6 ++ (olderOptimalClause04Binary0Chunk7 ++ (olderOptimalClause04Binary0Chunk8 ++ (olderOptimalClause04Binary0Chunk9 ++ (olderOptimalClause04Binary0Chunk10))))))))))
theorem olderOptimalClause04Binary0_all_checked : ∀ c ∈ olderOptimalClause04Binary0Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False := by
  intro c hc
  simp only [olderOptimalClause04Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary0Chunk0_checked c h0
  · exact olderOptimalClause04Binary0Chunk1_checked c h1
  · exact olderOptimalClause04Binary0Chunk2_checked c h2
  · exact olderOptimalClause04Binary0Chunk3_checked c h3
  · exact olderOptimalClause04Binary0Chunk4_checked c h4
  · exact olderOptimalClause04Binary0Chunk5_checked c h5
  · exact olderOptimalClause04Binary0Chunk6_checked c h6
  · exact olderOptimalClause04Binary0Chunk7_checked c h7
  · exact olderOptimalClause04Binary0Chunk8_checked c h8
  · exact olderOptimalClause04Binary0Chunk9_checked c h9
  · exact olderOptimalClause04Binary0Chunk10_checked c h10
theorem olderOptimalClause04Binary0_support_list_exact :
    olderOptimalClause04Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary0Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary0_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary0Zeros olderOptimalClause04Binary0False
    olderOptimalClause04Binary0Certificates 5 (by decide) olderOptimalClause04Binary0_all_checked olderOptimalClause04Binary0_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
      · simp [olderOptimalClause04Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 7, 11, 12, 14}
def olderOptimalClause04Binary1False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 8)], [(1, 3), (-1, 5), (2, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary1Chunk0_check :
    olderOptimalClause04Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk0 olderOptimalClause04Binary1Chunk0_check
def olderOptimalClause04Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 8)], [(1, 3), (-1, 7), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(1, 3), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 8)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 8)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary1Chunk1_check :
    olderOptimalClause04Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk1 olderOptimalClause04Binary1Chunk1_check
def olderOptimalClause04Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 9)], [(-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary1Chunk2_check :
    olderOptimalClause04Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk2 olderOptimalClause04Binary1Chunk2_check
def olderOptimalClause04Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary1Chunk3_check :
    olderOptimalClause04Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk3 olderOptimalClause04Binary1Chunk3_check
def olderOptimalClause04Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 14)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 9)], [(-1, 1), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8)], [(1, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩]
theorem olderOptimalClause04Binary1Chunk4_check :
    olderOptimalClause04Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk4 olderOptimalClause04Binary1Chunk4_check
def olderOptimalClause04Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary1Chunk5_check :
    olderOptimalClause04Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk5 olderOptimalClause04Binary1Chunk5_check
def olderOptimalClause04Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩]
theorem olderOptimalClause04Binary1Chunk6_check :
    olderOptimalClause04Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk6 olderOptimalClause04Binary1Chunk6_check
def olderOptimalClause04Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(1, 3), (-1, 5), (1, 12)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 9)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary1Chunk7_check :
    olderOptimalClause04Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk7 olderOptimalClause04Binary1Chunk7_check
def olderOptimalClause04Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 9)], [(-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 9)], [(-1, 3), (1, 5), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩]
theorem olderOptimalClause04Binary1Chunk8_check :
    olderOptimalClause04Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk8 olderOptimalClause04Binary1Chunk8_check
def olderOptimalClause04Binary1Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩]
theorem olderOptimalClause04Binary1Chunk9_check :
    olderOptimalClause04Binary1Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk9 olderOptimalClause04Binary1Chunk9_check
def olderOptimalClause04Binary1Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary1Chunk10_check :
    olderOptimalClause04Binary1Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False) = true := by decide
theorem olderOptimalClause04Binary1Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary1Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False olderOptimalClause04Binary1Chunk10 olderOptimalClause04Binary1Chunk10_check
def olderOptimalClause04Binary1Certificates : List TableSupportCertificate := olderOptimalClause04Binary1Chunk0 ++ (olderOptimalClause04Binary1Chunk1 ++ (olderOptimalClause04Binary1Chunk2 ++ (olderOptimalClause04Binary1Chunk3 ++ (olderOptimalClause04Binary1Chunk4 ++ (olderOptimalClause04Binary1Chunk5 ++ (olderOptimalClause04Binary1Chunk6 ++ (olderOptimalClause04Binary1Chunk7 ++ (olderOptimalClause04Binary1Chunk8 ++ (olderOptimalClause04Binary1Chunk9 ++ (olderOptimalClause04Binary1Chunk10))))))))))
theorem olderOptimalClause04Binary1_all_checked : ∀ c ∈ olderOptimalClause04Binary1Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False := by
  intro c hc
  simp only [olderOptimalClause04Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary1Chunk0_checked c h0
  · exact olderOptimalClause04Binary1Chunk1_checked c h1
  · exact olderOptimalClause04Binary1Chunk2_checked c h2
  · exact olderOptimalClause04Binary1Chunk3_checked c h3
  · exact olderOptimalClause04Binary1Chunk4_checked c h4
  · exact olderOptimalClause04Binary1Chunk5_checked c h5
  · exact olderOptimalClause04Binary1Chunk6_checked c h6
  · exact olderOptimalClause04Binary1Chunk7_checked c h7
  · exact olderOptimalClause04Binary1Chunk8_checked c h8
  · exact olderOptimalClause04Binary1Chunk9_checked c h9
  · exact olderOptimalClause04Binary1Chunk10_checked c h10
theorem olderOptimalClause04Binary1_support_list_exact :
    olderOptimalClause04Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary1Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary1_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary1Zeros olderOptimalClause04Binary1False
    olderOptimalClause04Binary1Certificates 5 (by decide) olderOptimalClause04Binary1_all_checked olderOptimalClause04Binary1_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause04Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
      · simp [olderOptimalClause04Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 6, 11, 12, 14}
def olderOptimalClause04Binary2False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary2Chunk0_check :
    olderOptimalClause04Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk0 olderOptimalClause04Binary2Chunk0_check
def olderOptimalClause04Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩]
theorem olderOptimalClause04Binary2Chunk1_check :
    olderOptimalClause04Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk1 olderOptimalClause04Binary2Chunk1_check
def olderOptimalClause04Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary2Chunk2_check :
    olderOptimalClause04Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk2 olderOptimalClause04Binary2Chunk2_check
def olderOptimalClause04Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 0), (-1, 2), (1, 11), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 9)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary2Chunk3_check :
    olderOptimalClause04Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk3 olderOptimalClause04Binary2Chunk3_check
def olderOptimalClause04Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 9)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 9)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩]
theorem olderOptimalClause04Binary2Chunk4_check :
    olderOptimalClause04Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk4 olderOptimalClause04Binary2Chunk4_check
def olderOptimalClause04Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 9)], [(1, 4), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk5_check :
    olderOptimalClause04Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk5 olderOptimalClause04Binary2Chunk5_check
def olderOptimalClause04Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk6_check :
    olderOptimalClause04Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk6 olderOptimalClause04Binary2Chunk6_check
def olderOptimalClause04Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 9)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 9)], [(1, 4), (1, 11), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk7_check :
    olderOptimalClause04Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk7 olderOptimalClause04Binary2Chunk7_check
def olderOptimalClause04Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 9)], [(1, 0), (1, 11), (-1, 14)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk8_check :
    olderOptimalClause04Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk8 olderOptimalClause04Binary2Chunk8_check
def olderOptimalClause04Binary2Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 9)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk9_check :
    olderOptimalClause04Binary2Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk9 olderOptimalClause04Binary2Chunk9_check
def olderOptimalClause04Binary2Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 9)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary2Chunk10_check :
    olderOptimalClause04Binary2Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False) = true := by decide
theorem olderOptimalClause04Binary2Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary2Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False olderOptimalClause04Binary2Chunk10 olderOptimalClause04Binary2Chunk10_check
def olderOptimalClause04Binary2Certificates : List TableSupportCertificate := olderOptimalClause04Binary2Chunk0 ++ (olderOptimalClause04Binary2Chunk1 ++ (olderOptimalClause04Binary2Chunk2 ++ (olderOptimalClause04Binary2Chunk3 ++ (olderOptimalClause04Binary2Chunk4 ++ (olderOptimalClause04Binary2Chunk5 ++ (olderOptimalClause04Binary2Chunk6 ++ (olderOptimalClause04Binary2Chunk7 ++ (olderOptimalClause04Binary2Chunk8 ++ (olderOptimalClause04Binary2Chunk9 ++ (olderOptimalClause04Binary2Chunk10))))))))))
theorem olderOptimalClause04Binary2_all_checked : ∀ c ∈ olderOptimalClause04Binary2Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False := by
  intro c hc
  simp only [olderOptimalClause04Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary2Chunk0_checked c h0
  · exact olderOptimalClause04Binary2Chunk1_checked c h1
  · exact olderOptimalClause04Binary2Chunk2_checked c h2
  · exact olderOptimalClause04Binary2Chunk3_checked c h3
  · exact olderOptimalClause04Binary2Chunk4_checked c h4
  · exact olderOptimalClause04Binary2Chunk5_checked c h5
  · exact olderOptimalClause04Binary2Chunk6_checked c h6
  · exact olderOptimalClause04Binary2Chunk7_checked c h7
  · exact olderOptimalClause04Binary2Chunk8_checked c h8
  · exact olderOptimalClause04Binary2Chunk9_checked c h9
  · exact olderOptimalClause04Binary2Chunk10_checked c h10
theorem olderOptimalClause04Binary2_support_list_exact :
    olderOptimalClause04Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary2Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary2_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary2Zeros olderOptimalClause04Binary2False
    olderOptimalClause04Binary2Certificates 5 (by decide) olderOptimalClause04Binary2_all_checked olderOptimalClause04Binary2_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause04Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
      · simp [olderOptimalClause04Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 7, 10, 13, 15}
def olderOptimalClause04Binary3False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 9)], [(1, 3), (-1, 5), (2, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 9)], [(1, 1), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(2, 1), (-1, 3), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary3Chunk0_check :
    olderOptimalClause04Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk0 olderOptimalClause04Binary3Chunk0_check
def olderOptimalClause04Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary3Chunk1_check :
    olderOptimalClause04Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk1 olderOptimalClause04Binary3Chunk1_check
def olderOptimalClause04Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 8)], [(1, 5), (-1, 7), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 2), (1, 9)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 9)], [(1, 3), (-1, 5), (2, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary3Chunk2_check :
    olderOptimalClause04Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk2 olderOptimalClause04Binary3Chunk2_check
def olderOptimalClause04Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 2), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 8), (1, 14)], [(1, 1), (-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary3Chunk3_check :
    olderOptimalClause04Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk3 olderOptimalClause04Binary3Chunk3_check
def olderOptimalClause04Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 8)], [(-1, 1), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8)], [(-1, 1), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary3Chunk4_check :
    olderOptimalClause04Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk4 olderOptimalClause04Binary3Chunk4_check
def olderOptimalClause04Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 8)], [(-1, 1), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 5), (-1, 7), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 9)], [(1, 3), (-1, 5), (2, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 9)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary3Chunk5_check :
    olderOptimalClause04Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk5 olderOptimalClause04Binary3Chunk5_check
def olderOptimalClause04Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary3Chunk6_check :
    olderOptimalClause04Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk6 olderOptimalClause04Binary3Chunk6_check
def olderOptimalClause04Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary3Chunk7_check :
    olderOptimalClause04Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk7 olderOptimalClause04Binary3Chunk7_check
def olderOptimalClause04Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(-1, 3), (1, 5), (1, 10)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 9)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 9)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary3Chunk8_check :
    olderOptimalClause04Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk8 olderOptimalClause04Binary3Chunk8_check
def olderOptimalClause04Binary3Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary3Chunk9_check :
    olderOptimalClause04Binary3Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk9 olderOptimalClause04Binary3Chunk9_check
def olderOptimalClause04Binary3Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary3Chunk10_check :
    olderOptimalClause04Binary3Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False) = true := by decide
theorem olderOptimalClause04Binary3Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary3Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False olderOptimalClause04Binary3Chunk10 olderOptimalClause04Binary3Chunk10_check
def olderOptimalClause04Binary3Certificates : List TableSupportCertificate := olderOptimalClause04Binary3Chunk0 ++ (olderOptimalClause04Binary3Chunk1 ++ (olderOptimalClause04Binary3Chunk2 ++ (olderOptimalClause04Binary3Chunk3 ++ (olderOptimalClause04Binary3Chunk4 ++ (olderOptimalClause04Binary3Chunk5 ++ (olderOptimalClause04Binary3Chunk6 ++ (olderOptimalClause04Binary3Chunk7 ++ (olderOptimalClause04Binary3Chunk8 ++ (olderOptimalClause04Binary3Chunk9 ++ (olderOptimalClause04Binary3Chunk10))))))))))
theorem olderOptimalClause04Binary3_all_checked : ∀ c ∈ olderOptimalClause04Binary3Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False := by
  intro c hc
  simp only [olderOptimalClause04Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary3Chunk0_checked c h0
  · exact olderOptimalClause04Binary3Chunk1_checked c h1
  · exact olderOptimalClause04Binary3Chunk2_checked c h2
  · exact olderOptimalClause04Binary3Chunk3_checked c h3
  · exact olderOptimalClause04Binary3Chunk4_checked c h4
  · exact olderOptimalClause04Binary3Chunk5_checked c h5
  · exact olderOptimalClause04Binary3Chunk6_checked c h6
  · exact olderOptimalClause04Binary3Chunk7_checked c h7
  · exact olderOptimalClause04Binary3Chunk8_checked c h8
  · exact olderOptimalClause04Binary3Chunk9_checked c h9
  · exact olderOptimalClause04Binary3Chunk10_checked c h10
theorem olderOptimalClause04Binary3_support_list_exact :
    olderOptimalClause04Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary3Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary3_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary3Zeros olderOptimalClause04Binary3False
    olderOptimalClause04Binary3Certificates 5 (by decide) olderOptimalClause04Binary3_all_checked olderOptimalClause04Binary3_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
      · simp [olderOptimalClause04Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 7, 10, 12, 14}
def olderOptimalClause04Binary4False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary4Chunk0_check :
    olderOptimalClause04Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk0 olderOptimalClause04Binary4Chunk0_check
def olderOptimalClause04Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary4Chunk1_check :
    olderOptimalClause04Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk1 olderOptimalClause04Binary4Chunk1_check
def olderOptimalClause04Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary4Chunk2_check :
    olderOptimalClause04Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk2 olderOptimalClause04Binary4Chunk2_check
def olderOptimalClause04Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary4Chunk3_check :
    olderOptimalClause04Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk3 olderOptimalClause04Binary4Chunk3_check
def olderOptimalClause04Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 8)], [(-1, 0), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8), (1, 11)], [(-1, 0), (1, 7), (2, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary4Chunk4_check :
    olderOptimalClause04Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk4 olderOptimalClause04Binary4Chunk4_check
def olderOptimalClause04Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk5_check :
    olderOptimalClause04Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk5 olderOptimalClause04Binary4Chunk5_check
def olderOptimalClause04Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk6_check :
    olderOptimalClause04Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk6 olderOptimalClause04Binary4Chunk6_check
def olderOptimalClause04Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk7_check :
    olderOptimalClause04Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk7 olderOptimalClause04Binary4Chunk7_check
def olderOptimalClause04Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk8_check :
    olderOptimalClause04Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk8 olderOptimalClause04Binary4Chunk8_check
def olderOptimalClause04Binary4Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk9_check :
    olderOptimalClause04Binary4Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk9 olderOptimalClause04Binary4Chunk9_check
def olderOptimalClause04Binary4Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary4Chunk10_check :
    olderOptimalClause04Binary4Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False) = true := by decide
theorem olderOptimalClause04Binary4Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary4Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False olderOptimalClause04Binary4Chunk10 olderOptimalClause04Binary4Chunk10_check
def olderOptimalClause04Binary4Certificates : List TableSupportCertificate := olderOptimalClause04Binary4Chunk0 ++ (olderOptimalClause04Binary4Chunk1 ++ (olderOptimalClause04Binary4Chunk2 ++ (olderOptimalClause04Binary4Chunk3 ++ (olderOptimalClause04Binary4Chunk4 ++ (olderOptimalClause04Binary4Chunk5 ++ (olderOptimalClause04Binary4Chunk6 ++ (olderOptimalClause04Binary4Chunk7 ++ (olderOptimalClause04Binary4Chunk8 ++ (olderOptimalClause04Binary4Chunk9 ++ (olderOptimalClause04Binary4Chunk10))))))))))
theorem olderOptimalClause04Binary4_all_checked : ∀ c ∈ olderOptimalClause04Binary4Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False := by
  intro c hc
  simp only [olderOptimalClause04Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary4Chunk0_checked c h0
  · exact olderOptimalClause04Binary4Chunk1_checked c h1
  · exact olderOptimalClause04Binary4Chunk2_checked c h2
  · exact olderOptimalClause04Binary4Chunk3_checked c h3
  · exact olderOptimalClause04Binary4Chunk4_checked c h4
  · exact olderOptimalClause04Binary4Chunk5_checked c h5
  · exact olderOptimalClause04Binary4Chunk6_checked c h6
  · exact olderOptimalClause04Binary4Chunk7_checked c h7
  · exact olderOptimalClause04Binary4Chunk8_checked c h8
  · exact olderOptimalClause04Binary4Chunk9_checked c h9
  · exact olderOptimalClause04Binary4Chunk10_checked c h10
theorem olderOptimalClause04Binary4_support_list_exact :
    olderOptimalClause04Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary4Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary4_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary4Zeros olderOptimalClause04Binary4False
    olderOptimalClause04Binary4Certificates 5 (by decide) olderOptimalClause04Binary4_all_checked olderOptimalClause04Binary4_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause04Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
      · simp [olderOptimalClause04Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 6, 11, 13, 15}
def olderOptimalClause04Binary5False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(-1, 1), (1, 4), (2, 11), (1, 13), (-2, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 1), (-2, 3), (1, 4), (2, 11), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(-1, 3), (1, 4), (2, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 9)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 9)], [(1, 1), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 9)], [(2, 1), (-1, 3), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary5Chunk0_check :
    olderOptimalClause04Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk0 olderOptimalClause04Binary5Chunk0_check
def olderOptimalClause04Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(-1, 3), (-1, 4), (2, 6), (2, 11), (1, 13), (-2, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(-1, 1), (1, 6), (2, 11), (1, 13), (-2, 15)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 1), (-2, 3), (1, 4), (2, 11), (-1, 13)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 9)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary5Chunk1_check :
    olderOptimalClause04Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk1 olderOptimalClause04Binary5Chunk1_check
def olderOptimalClause04Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 9)], [(2, 1), (-1, 3), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 8)], [(-1, 1), (2, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 9)], [(1, 4), (-1, 6), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary5Chunk2_check :
    olderOptimalClause04Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk2 olderOptimalClause04Binary5Chunk2_check
def olderOptimalClause04Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary5Chunk3_check :
    olderOptimalClause04Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk3 olderOptimalClause04Binary5Chunk3_check
def olderOptimalClause04Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 8)], [(-1, 1), (1, 4), (1, 11)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 13)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 4), (-1, 6), (1, 15)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(-1, 3), (1, 4), (1, 11)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 9)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩]
theorem olderOptimalClause04Binary5Chunk4_check :
    olderOptimalClause04Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk4 olderOptimalClause04Binary5Chunk4_check
def olderOptimalClause04Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 9)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 9)], [(1, 4), (-1, 6), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 1), (1, 4), (-1, 13)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 4), (1, 11), (-1, 13)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 1), (1, 4), (-1, 13)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary5Chunk5_check :
    olderOptimalClause04Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk5 olderOptimalClause04Binary5Chunk5_check
def olderOptimalClause04Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary5Chunk6_check :
    olderOptimalClause04Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk6 olderOptimalClause04Binary5Chunk6_check
def olderOptimalClause04Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 9)], [(1, 3)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 1), (1, 4), (-1, 13)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary5Chunk7_check :
    olderOptimalClause04Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk7 olderOptimalClause04Binary5Chunk7_check
def olderOptimalClause04Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderOptimalClause04Binary5Chunk8_check :
    olderOptimalClause04Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk8 olderOptimalClause04Binary5Chunk8_check
def olderOptimalClause04Binary5Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderOptimalClause04Binary5Chunk9_check :
    olderOptimalClause04Binary5Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk9 olderOptimalClause04Binary5Chunk9_check
def olderOptimalClause04Binary5Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary5Chunk10_check :
    olderOptimalClause04Binary5Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False) = true := by decide
theorem olderOptimalClause04Binary5Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary5Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False olderOptimalClause04Binary5Chunk10 olderOptimalClause04Binary5Chunk10_check
def olderOptimalClause04Binary5Certificates : List TableSupportCertificate := olderOptimalClause04Binary5Chunk0 ++ (olderOptimalClause04Binary5Chunk1 ++ (olderOptimalClause04Binary5Chunk2 ++ (olderOptimalClause04Binary5Chunk3 ++ (olderOptimalClause04Binary5Chunk4 ++ (olderOptimalClause04Binary5Chunk5 ++ (olderOptimalClause04Binary5Chunk6 ++ (olderOptimalClause04Binary5Chunk7 ++ (olderOptimalClause04Binary5Chunk8 ++ (olderOptimalClause04Binary5Chunk9 ++ (olderOptimalClause04Binary5Chunk10))))))))))
theorem olderOptimalClause04Binary5_all_checked : ∀ c ∈ olderOptimalClause04Binary5Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False := by
  intro c hc
  simp only [olderOptimalClause04Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary5Chunk0_checked c h0
  · exact olderOptimalClause04Binary5Chunk1_checked c h1
  · exact olderOptimalClause04Binary5Chunk2_checked c h2
  · exact olderOptimalClause04Binary5Chunk3_checked c h3
  · exact olderOptimalClause04Binary5Chunk4_checked c h4
  · exact olderOptimalClause04Binary5Chunk5_checked c h5
  · exact olderOptimalClause04Binary5Chunk6_checked c h6
  · exact olderOptimalClause04Binary5Chunk7_checked c h7
  · exact olderOptimalClause04Binary5Chunk8_checked c h8
  · exact olderOptimalClause04Binary5Chunk9_checked c h9
  · exact olderOptimalClause04Binary5Chunk10_checked c h10
theorem olderOptimalClause04Binary5_support_list_exact :
    olderOptimalClause04Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary5Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary5_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary5Zeros olderOptimalClause04Binary5False
    olderOptimalClause04Binary5Certificates 5 (by decide) olderOptimalClause04Binary5_all_checked olderOptimalClause04Binary5_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
      · simp [olderOptimalClause04Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 6, 10, 12, 14}
def olderOptimalClause04Binary6False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary6Chunk0_check :
    olderOptimalClause04Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk0 olderOptimalClause04Binary6Chunk0_check
def olderOptimalClause04Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩]
theorem olderOptimalClause04Binary6Chunk1_check :
    olderOptimalClause04Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk1 olderOptimalClause04Binary6Chunk1_check
def olderOptimalClause04Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩]
theorem olderOptimalClause04Binary6Chunk2_check :
    olderOptimalClause04Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk2 olderOptimalClause04Binary6Chunk2_check
def olderOptimalClause04Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 8)], [(1, 1), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 1), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 8)], [(1, 1), (-1, 6), (1, 10)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary6Chunk3_check :
    olderOptimalClause04Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk3 olderOptimalClause04Binary6Chunk3_check
def olderOptimalClause04Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 8)], [(-1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 8)], [(-1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary6Chunk4_check :
    olderOptimalClause04Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk4 olderOptimalClause04Binary6Chunk4_check
def olderOptimalClause04Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary6Chunk5_check :
    olderOptimalClause04Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk5 olderOptimalClause04Binary6Chunk5_check
def olderOptimalClause04Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 10)]⟩]
theorem olderOptimalClause04Binary6Chunk6_check :
    olderOptimalClause04Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk6 olderOptimalClause04Binary6Chunk6_check
def olderOptimalClause04Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 8)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary6Chunk7_check :
    olderOptimalClause04Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk7 olderOptimalClause04Binary6Chunk7_check
def olderOptimalClause04Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderOptimalClause04Binary6Chunk8_check :
    olderOptimalClause04Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk8 olderOptimalClause04Binary6Chunk8_check
def olderOptimalClause04Binary6Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩]
theorem olderOptimalClause04Binary6Chunk9_check :
    olderOptimalClause04Binary6Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk9 olderOptimalClause04Binary6Chunk9_check
def olderOptimalClause04Binary6Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩]
theorem olderOptimalClause04Binary6Chunk10_check :
    olderOptimalClause04Binary6Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False) = true := by decide
theorem olderOptimalClause04Binary6Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary6Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False olderOptimalClause04Binary6Chunk10 olderOptimalClause04Binary6Chunk10_check
def olderOptimalClause04Binary6Certificates : List TableSupportCertificate := olderOptimalClause04Binary6Chunk0 ++ (olderOptimalClause04Binary6Chunk1 ++ (olderOptimalClause04Binary6Chunk2 ++ (olderOptimalClause04Binary6Chunk3 ++ (olderOptimalClause04Binary6Chunk4 ++ (olderOptimalClause04Binary6Chunk5 ++ (olderOptimalClause04Binary6Chunk6 ++ (olderOptimalClause04Binary6Chunk7 ++ (olderOptimalClause04Binary6Chunk8 ++ (olderOptimalClause04Binary6Chunk9 ++ (olderOptimalClause04Binary6Chunk10))))))))))
theorem olderOptimalClause04Binary6_all_checked : ∀ c ∈ olderOptimalClause04Binary6Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False := by
  intro c hc
  simp only [olderOptimalClause04Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary6Chunk0_checked c h0
  · exact olderOptimalClause04Binary6Chunk1_checked c h1
  · exact olderOptimalClause04Binary6Chunk2_checked c h2
  · exact olderOptimalClause04Binary6Chunk3_checked c h3
  · exact olderOptimalClause04Binary6Chunk4_checked c h4
  · exact olderOptimalClause04Binary6Chunk5_checked c h5
  · exact olderOptimalClause04Binary6Chunk6_checked c h6
  · exact olderOptimalClause04Binary6Chunk7_checked c h7
  · exact olderOptimalClause04Binary6Chunk8_checked c h8
  · exact olderOptimalClause04Binary6Chunk9_checked c h9
  · exact olderOptimalClause04Binary6Chunk10_checked c h10
theorem olderOptimalClause04Binary6_support_list_exact :
    olderOptimalClause04Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary6Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary6_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary6Zeros olderOptimalClause04Binary6False
    olderOptimalClause04Binary6Certificates 5 (by decide) olderOptimalClause04Binary6_all_checked olderOptimalClause04Binary6_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause04Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
      · simp [olderOptimalClause04Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause04Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 7, 11, 13, 15}
def olderOptimalClause04Binary7False : Finset (Fin 16) := {8, 9}
def olderOptimalClause04Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 8)], [(1, 2), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 8)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 8)], [(1, 2), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary7Chunk0_check :
    olderOptimalClause04Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk0_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk0 olderOptimalClause04Binary7Chunk0_check
def olderOptimalClause04Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 8)], [(1, 0), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 8)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 8)], [(1, 11)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 9)], [(1, 0), (-1, 7), (1, 13)]⟩]
theorem olderOptimalClause04Binary7Chunk1_check :
    olderOptimalClause04Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk1_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk1 olderOptimalClause04Binary7Chunk1_check
def olderOptimalClause04Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 8)], [(1, 0), (-1, 5), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 8)], [(2, 0), (-1, 2), (-1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 8)], [(1, 0), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 8)], [(1, 2), (-1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 9)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause04Binary7Chunk2_check :
    olderOptimalClause04Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk2_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk2 olderOptimalClause04Binary7Chunk2_check
def olderOptimalClause04Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 8)], [(-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 9)], [(1, 0), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 8)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 8)], [(1, 13)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 8)], [(1, 0), (-2, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩]
theorem olderOptimalClause04Binary7Chunk3_check :
    olderOptimalClause04Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk3_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk3 olderOptimalClause04Binary7Chunk3_check
def olderOptimalClause04Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 9)], [(-1, 0), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩]
theorem olderOptimalClause04Binary7Chunk4_check :
    olderOptimalClause04Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk4_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk4 olderOptimalClause04Binary7Chunk4_check
def olderOptimalClause04Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk5_check :
    olderOptimalClause04Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk5_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk5 olderOptimalClause04Binary7Chunk5_check
def olderOptimalClause04Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk6_check :
    olderOptimalClause04Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk6_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk6 olderOptimalClause04Binary7Chunk6_check
def olderOptimalClause04Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk7_check :
    olderOptimalClause04Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk7_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk7 olderOptimalClause04Binary7Chunk7_check
def olderOptimalClause04Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk8_check :
    olderOptimalClause04Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk8_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk8 olderOptimalClause04Binary7Chunk8_check
def olderOptimalClause04Binary7Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk9_check :
    olderOptimalClause04Binary7Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk9_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk9, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk9 olderOptimalClause04Binary7Chunk9_check
def olderOptimalClause04Binary7Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderOptimalClause04Binary7Chunk10_check :
    olderOptimalClause04Binary7Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False) = true := by decide
theorem olderOptimalClause04Binary7Chunk10_checked : ∀ c ∈ olderOptimalClause04Binary7Chunk10, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False olderOptimalClause04Binary7Chunk10 olderOptimalClause04Binary7Chunk10_check
def olderOptimalClause04Binary7Certificates : List TableSupportCertificate := olderOptimalClause04Binary7Chunk0 ++ (olderOptimalClause04Binary7Chunk1 ++ (olderOptimalClause04Binary7Chunk2 ++ (olderOptimalClause04Binary7Chunk3 ++ (olderOptimalClause04Binary7Chunk4 ++ (olderOptimalClause04Binary7Chunk5 ++ (olderOptimalClause04Binary7Chunk6 ++ (olderOptimalClause04Binary7Chunk7 ++ (olderOptimalClause04Binary7Chunk8 ++ (olderOptimalClause04Binary7Chunk9 ++ (olderOptimalClause04Binary7Chunk10))))))))))
theorem olderOptimalClause04Binary7_all_checked : ∀ c ∈ olderOptimalClause04Binary7Certificates, c.Checked fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False := by
  intro c hc
  simp only [olderOptimalClause04Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderOptimalClause04Binary7Chunk0_checked c h0
  · exact olderOptimalClause04Binary7Chunk1_checked c h1
  · exact olderOptimalClause04Binary7Chunk2_checked c h2
  · exact olderOptimalClause04Binary7Chunk3_checked c h3
  · exact olderOptimalClause04Binary7Chunk4_checked c h4
  · exact olderOptimalClause04Binary7Chunk5_checked c h5
  · exact olderOptimalClause04Binary7Chunk6_checked c h6
  · exact olderOptimalClause04Binary7Chunk7_checked c h7
  · exact olderOptimalClause04Binary7Chunk8_checked c h8
  · exact olderOptimalClause04Binary7Chunk9_checked c h9
  · exact olderOptimalClause04Binary7Chunk10_checked c h10
theorem olderOptimalClause04Binary7_support_list_exact :
    olderOptimalClause04Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderOptimalClause04Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderOptimalClause04Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause04Binary7Certificates fixedNimplyRow1SupportList 5
    olderOptimalClause04Binary7_support_list_exact fixedNimplyRow1_coverage_check
theorem olderOptimalClause04Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause04Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause04Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause04Binary7Zeros olderOptimalClause04Binary7False
    olderOptimalClause04Binary7Certificates 5 (by decide) olderOptimalClause04Binary7_all_checked olderOptimalClause04Binary7_support_coverage q hn hz hb
  omega
theorem olderOptimalClause04Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderOptimalClause04Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause04Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause04Predicate henc true false false true (by decide)
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
      · simp [olderOptimalClause04Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderOptimalClause04_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    6 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderOptimalClause04Binary0_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary1_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary2_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary3_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary4_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary5_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary6_minimum_qubo_support q henc hw
  · exact olderOptimalClause04Binary7_minimum_qubo_support q henc hw
theorem olderOptimalClause04_source_binary_support_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboSupportSize olderOptimalClause04Qubo ≤ quboSupportSize q := by
  rw [olderOptimalClause04_coefficient_metrics.1]
  exact olderOptimalClause04_source_binary_support_lower_bound fa fb fs q henc hw
theorem olderOptimalClause04_source_binary_magnitude_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate))
    (hw : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboCoefficientBound olderOptimalClause04Qubo ≤ quboCoefficientBound q := by
  rw [olderOptimalClause04_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := olderOptimalClause04_source_binary_support_lower_bound fa fb fs q henc hw
  omega

-- ENTIRE original source row; all source binary substitutions and unrestricted integer competitors.
theorem olderOptimalClause04_full_original_source_row :
    (∀ a b c s, olderOptimalClause04Qubo.eval (ternaryAuxiliaryAssignment a b c s) =
      olderOptimalClause04Literal a b c s) ∧
    TernaryTableCertificate olderOptimalClause04Literal olderOptimalClause04Predicate olderOptimalClause04Witness ∧
    RealizesCost (ternaryTableEnergy olderOptimalClause04Qubo)
      (fun x => if olderOptimalClause04Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    ternaryMinimumOneAuxiliary 239 ∧
    (quboSupportSize olderOptimalClause04Qubo = 6 ∧
      quboCoefficientBound olderOptimalClause04Qubo = 1 ∧ olderOptimalClause04Qubo.constant = 0) ∧
    (∀ (g : Bool → Bool → Bool),
      (∃ fa fb fs, ∀ a b, g a b = ternaryBinaryWitness fa fb fs a b) →
      ∀ q : Quadratic 4,
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause04Predicate) →
      (∀ a b c, olderOptimalClause04Predicate a b c = true →
        q.eval (ternaryAuxiliaryAssignment a b c (g a b)) = 0) →
      quboSupportSize olderOptimalClause04Qubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderOptimalClause04Qubo ≤ quboCoefficientBound q) := by
  refine ⟨olderOptimalClause04_literal_correct, olderOptimalClause04_literal_certificate,
    olderOptimalClause04_realizes_unit_cost, olderOptimalClause04_minimum_one_auxiliary,
    olderOptimalClause04_coefficient_metrics, ?_⟩
  intro g hg q henc hw
  obtain ⟨fa, fb, fs, heq⟩ := hg
  have hw' : ∀ a b c, olderOptimalClause04Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0 := by
    intro a b c hp
    rw [← heq a b]
    exact hw a b c hp
  exact ⟨olderOptimalClause04_source_binary_support_optimal fa fb fs q henc hw',
    olderOptimalClause04_source_binary_magnitude_optimal fa fb fs q henc hw'⟩
end CryptoQUBO
