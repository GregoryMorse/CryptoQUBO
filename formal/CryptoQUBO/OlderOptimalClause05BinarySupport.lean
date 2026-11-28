module
public import CryptoQUBO.OlderOptimalClause08BinarySupport
public import CryptoQUBO.OlderSynthesisObjective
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
def olderOptimalClause05Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 8, 10, 13, 15}
def olderOptimalClause05Binary0False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary0Chunk0_check :
    olderOptimalClause05Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk0 olderOptimalClause05Binary0Chunk0_check
def olderOptimalClause05Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩]
theorem olderOptimalClause05Binary0Chunk1_check :
    olderOptimalClause05Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk1 olderOptimalClause05Binary0Chunk1_check
def olderOptimalClause05Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 0), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary0Chunk2_check :
    olderOptimalClause05Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk2 olderOptimalClause05Binary0Chunk2_check
def olderOptimalClause05Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩]
theorem olderOptimalClause05Binary0Chunk3_check :
    olderOptimalClause05Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk3 olderOptimalClause05Binary0Chunk3_check
def olderOptimalClause05Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 0), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderOptimalClause05Binary0Chunk4_check :
    olderOptimalClause05Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk4 olderOptimalClause05Binary0Chunk4_check
def olderOptimalClause05Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary0Chunk5_check :
    olderOptimalClause05Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk5 olderOptimalClause05Binary0Chunk5_check
def olderOptimalClause05Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary0Chunk6_check :
    olderOptimalClause05Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk6 olderOptimalClause05Binary0Chunk6_check
def olderOptimalClause05Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 2), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary0Chunk7_check :
    olderOptimalClause05Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk7 olderOptimalClause05Binary0Chunk7_check
def olderOptimalClause05Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 7)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 0), (1, 15)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 7)], [(2, 0), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 10), (1, 15)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11)], [(2, 0), (-1, 13), (2, 15)]⟩]
theorem olderOptimalClause05Binary0Chunk8_check :
    olderOptimalClause05Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False) = true := by decide
theorem olderOptimalClause05Binary0Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary0Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False olderOptimalClause05Binary0Chunk8 olderOptimalClause05Binary0Chunk8_check
def olderOptimalClause05Binary0Certificates : List TableSupportCertificate := olderOptimalClause05Binary0Chunk0 ++ (olderOptimalClause05Binary0Chunk1 ++ (olderOptimalClause05Binary0Chunk2 ++ (olderOptimalClause05Binary0Chunk3 ++ (olderOptimalClause05Binary0Chunk4 ++ (olderOptimalClause05Binary0Chunk5 ++ (olderOptimalClause05Binary0Chunk6 ++ (olderOptimalClause05Binary0Chunk7 ++ (olderOptimalClause05Binary0Chunk8))))))))
theorem olderOptimalClause05Binary0_all_checked : ∀ c ∈ olderOptimalClause05Binary0Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False := by
  intro c hc
  simp only [olderOptimalClause05Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary0Chunk0_checked c h0
  · exact olderOptimalClause05Binary0Chunk1_checked c h1
  · exact olderOptimalClause05Binary0Chunk2_checked c h2
  · exact olderOptimalClause05Binary0Chunk3_checked c h3
  · exact olderOptimalClause05Binary0Chunk4_checked c h4
  · exact olderOptimalClause05Binary0Chunk5_checked c h5
  · exact olderOptimalClause05Binary0Chunk6_checked c h6
  · exact olderOptimalClause05Binary0Chunk7_checked c h7
  · exact olderOptimalClause05Binary0Chunk8_checked c h8
theorem olderOptimalClause05Binary0_support_list_exact :
    olderOptimalClause05Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary0Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary0_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary0Zeros olderOptimalClause05Binary0False
    olderOptimalClause05Binary0Certificates 4 (by decide) olderOptimalClause05Binary0_all_checked olderOptimalClause05Binary0_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
      · simp [olderOptimalClause05Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 9, 11, 12, 14}
def olderOptimalClause05Binary1False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(1, 3), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(1, 3), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 3), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 7)], [(1, 5)]⟩]
theorem olderOptimalClause05Binary1Chunk0_check :
    olderOptimalClause05Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk0 olderOptimalClause05Binary1Chunk0_check
def olderOptimalClause05Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 5), (-1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk1_check :
    olderOptimalClause05Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk1 olderOptimalClause05Binary1Chunk1_check
def olderOptimalClause05Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 5), (-1, 9), (1, 14)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk2_check :
    olderOptimalClause05Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk2 olderOptimalClause05Binary1Chunk2_check
def olderOptimalClause05Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderOptimalClause05Binary1Chunk3_check :
    olderOptimalClause05Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk3 olderOptimalClause05Binary1Chunk3_check
def olderOptimalClause05Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk4_check :
    olderOptimalClause05Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk4 olderOptimalClause05Binary1Chunk4_check
def olderOptimalClause05Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 5), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 7)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk5_check :
    olderOptimalClause05Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk5 olderOptimalClause05Binary1Chunk5_check
def olderOptimalClause05Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 7)], [(1, 11)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 3), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(1, 1), (1, 3), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk6_check :
    olderOptimalClause05Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk6 olderOptimalClause05Binary1Chunk6_check
def olderOptimalClause05Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 7)], [(2, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 7)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 7)], [(1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk7_check :
    olderOptimalClause05Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk7 olderOptimalClause05Binary1Chunk7_check
def olderOptimalClause05Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 1), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(1, 1), (1, 3), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary1Chunk8_check :
    olderOptimalClause05Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False) = true := by decide
theorem olderOptimalClause05Binary1Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary1Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False olderOptimalClause05Binary1Chunk8 olderOptimalClause05Binary1Chunk8_check
def olderOptimalClause05Binary1Certificates : List TableSupportCertificate := olderOptimalClause05Binary1Chunk0 ++ (olderOptimalClause05Binary1Chunk1 ++ (olderOptimalClause05Binary1Chunk2 ++ (olderOptimalClause05Binary1Chunk3 ++ (olderOptimalClause05Binary1Chunk4 ++ (olderOptimalClause05Binary1Chunk5 ++ (olderOptimalClause05Binary1Chunk6 ++ (olderOptimalClause05Binary1Chunk7 ++ (olderOptimalClause05Binary1Chunk8))))))))
theorem olderOptimalClause05Binary1_all_checked : ∀ c ∈ olderOptimalClause05Binary1Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False := by
  intro c hc
  simp only [olderOptimalClause05Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary1Chunk0_checked c h0
  · exact olderOptimalClause05Binary1Chunk1_checked c h1
  · exact olderOptimalClause05Binary1Chunk2_checked c h2
  · exact olderOptimalClause05Binary1Chunk3_checked c h3
  · exact olderOptimalClause05Binary1Chunk4_checked c h4
  · exact olderOptimalClause05Binary1Chunk5_checked c h5
  · exact olderOptimalClause05Binary1Chunk6_checked c h6
  · exact olderOptimalClause05Binary1Chunk7_checked c h7
  · exact olderOptimalClause05Binary1Chunk8_checked c h8
theorem olderOptimalClause05Binary1_support_list_exact :
    olderOptimalClause05Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary1Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary1_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary1Zeros olderOptimalClause05Binary1False
    olderOptimalClause05Binary1Certificates 4 (by decide) olderOptimalClause05Binary1_all_checked olderOptimalClause05Binary1_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause05Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
      · simp [olderOptimalClause05Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 9, 11, 12, 14}
def olderOptimalClause05Binary2False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary2Chunk0_check :
    olderOptimalClause05Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk0 olderOptimalClause05Binary2Chunk0_check
def olderOptimalClause05Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩]
theorem olderOptimalClause05Binary2Chunk1_check :
    olderOptimalClause05Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk1 olderOptimalClause05Binary2Chunk1_check
def olderOptimalClause05Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem olderOptimalClause05Binary2Chunk2_check :
    olderOptimalClause05Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk2 olderOptimalClause05Binary2Chunk2_check
def olderOptimalClause05Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 11), (1, 14)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩]
theorem olderOptimalClause05Binary2Chunk3_check :
    olderOptimalClause05Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk3 olderOptimalClause05Binary2Chunk3_check
def olderOptimalClause05Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary2Chunk4_check :
    olderOptimalClause05Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk4 olderOptimalClause05Binary2Chunk4_check
def olderOptimalClause05Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 4), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 11), (1, 14)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary2Chunk5_check :
    olderOptimalClause05Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk5 olderOptimalClause05Binary2Chunk5_check
def olderOptimalClause05Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary2Chunk6_check :
    olderOptimalClause05Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk6 olderOptimalClause05Binary2Chunk6_check
def olderOptimalClause05Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 2), (-1, 11), (1, 14)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary2Chunk7_check :
    olderOptimalClause05Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk7 olderOptimalClause05Binary2Chunk7_check
def olderOptimalClause05Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 0), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary2Chunk8_check :
    olderOptimalClause05Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False) = true := by decide
theorem olderOptimalClause05Binary2Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary2Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False olderOptimalClause05Binary2Chunk8 olderOptimalClause05Binary2Chunk8_check
def olderOptimalClause05Binary2Certificates : List TableSupportCertificate := olderOptimalClause05Binary2Chunk0 ++ (olderOptimalClause05Binary2Chunk1 ++ (olderOptimalClause05Binary2Chunk2 ++ (olderOptimalClause05Binary2Chunk3 ++ (olderOptimalClause05Binary2Chunk4 ++ (olderOptimalClause05Binary2Chunk5 ++ (olderOptimalClause05Binary2Chunk6 ++ (olderOptimalClause05Binary2Chunk7 ++ (olderOptimalClause05Binary2Chunk8))))))))
theorem olderOptimalClause05Binary2_all_checked : ∀ c ∈ olderOptimalClause05Binary2Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False := by
  intro c hc
  simp only [olderOptimalClause05Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary2Chunk0_checked c h0
  · exact olderOptimalClause05Binary2Chunk1_checked c h1
  · exact olderOptimalClause05Binary2Chunk2_checked c h2
  · exact olderOptimalClause05Binary2Chunk3_checked c h3
  · exact olderOptimalClause05Binary2Chunk4_checked c h4
  · exact olderOptimalClause05Binary2Chunk5_checked c h5
  · exact olderOptimalClause05Binary2Chunk6_checked c h6
  · exact olderOptimalClause05Binary2Chunk7_checked c h7
  · exact olderOptimalClause05Binary2Chunk8_checked c h8
theorem olderOptimalClause05Binary2_support_list_exact :
    olderOptimalClause05Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary2Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary2_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary2Zeros olderOptimalClause05Binary2False
    olderOptimalClause05Binary2Certificates 4 (by decide) olderOptimalClause05Binary2_all_checked olderOptimalClause05Binary2_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause05Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
      · simp [olderOptimalClause05Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 8, 10, 13, 15}
def olderOptimalClause05Binary3False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(-1, 3), (2, 5), (-1, 8), (2, 10), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(1, 5), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(-1, 3), (2, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(-1, 3), (2, 5), (1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(-2, 1), (1, 3), (2, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 7)], [(1, 5)]⟩]
theorem olderOptimalClause05Binary3Chunk0_check :
    olderOptimalClause05Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk0 olderOptimalClause05Binary3Chunk0_check
def olderOptimalClause05Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 3), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(-1, 3), (2, 5), (1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 3), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 3), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(2, 1), (-1, 5), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-2, 8), (1, 10), (1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk1_check :
    olderOptimalClause05Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk1 olderOptimalClause05Binary3Chunk1_check
def olderOptimalClause05Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 1), (2, 8), (-1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 1), (1, 8), (-1, 13)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 5), (1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(-1, 3), (2, 5), (1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk2_check :
    olderOptimalClause05Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk2 olderOptimalClause05Binary3Chunk2_check
def olderOptimalClause05Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(2, 1), (-1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(3, 1), (-1, 3), (-1, 5), (-1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(-1, 1), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩]
theorem olderOptimalClause05Binary3Chunk3_check :
    olderOptimalClause05Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk3 olderOptimalClause05Binary3Chunk3_check
def olderOptimalClause05Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 7)], [(1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(-2, 1), (1, 3), (2, 5), (1, 10), (-1, 15)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 10)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(-1, 1), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(-1, 1), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 7)], [(1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(-1, 1), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(-1, 3), (1, 8), (1, 15)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk4_check :
    olderOptimalClause05Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk4 olderOptimalClause05Binary3Chunk4_check
def olderOptimalClause05Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 5), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 5), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 10), (1, 15)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 7)], [(1, 1), (-1, 10), (1, 15)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 10)]⟩]
theorem olderOptimalClause05Binary3Chunk5_check :
    olderOptimalClause05Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk5 olderOptimalClause05Binary3Chunk5_check
def olderOptimalClause05Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 3), (2, 8), (-1, 10), (-2, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 3), (1, 10), (-1, 15)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(-1, 5), (1, 8), (1, 15)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(-1, 3), (1, 10), (1, 15)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 3), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 3), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk6_check :
    olderOptimalClause05Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk6 olderOptimalClause05Binary3Chunk6_check
def olderOptimalClause05Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 1), (1, 3), (-1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(-1, 1), (1, 3), (1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 3), (-1, 5), (1, 10), (1, 15)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(2, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(2, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(-1, 5), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(-1, 3), (2, 8), (-1, 10), (1, 15)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 8), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk7_check :
    olderOptimalClause05Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk7 olderOptimalClause05Binary3Chunk7_check
def olderOptimalClause05Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 3), (-1, 5), (1, 8), (1, 15)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(2, 1), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 1), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(3, 1), (-1, 3), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(2, 1), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(3, 1), (-1, 3), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(3, 1), (-1, 3), (-1, 5), (-1, 10), (1, 15)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary3Chunk8_check :
    olderOptimalClause05Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False) = true := by decide
theorem olderOptimalClause05Binary3Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary3Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False olderOptimalClause05Binary3Chunk8 olderOptimalClause05Binary3Chunk8_check
def olderOptimalClause05Binary3Certificates : List TableSupportCertificate := olderOptimalClause05Binary3Chunk0 ++ (olderOptimalClause05Binary3Chunk1 ++ (olderOptimalClause05Binary3Chunk2 ++ (olderOptimalClause05Binary3Chunk3 ++ (olderOptimalClause05Binary3Chunk4 ++ (olderOptimalClause05Binary3Chunk5 ++ (olderOptimalClause05Binary3Chunk6 ++ (olderOptimalClause05Binary3Chunk7 ++ (olderOptimalClause05Binary3Chunk8))))))))
theorem olderOptimalClause05Binary3_all_checked : ∀ c ∈ olderOptimalClause05Binary3Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False := by
  intro c hc
  simp only [olderOptimalClause05Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary3Chunk0_checked c h0
  · exact olderOptimalClause05Binary3Chunk1_checked c h1
  · exact olderOptimalClause05Binary3Chunk2_checked c h2
  · exact olderOptimalClause05Binary3Chunk3_checked c h3
  · exact olderOptimalClause05Binary3Chunk4_checked c h4
  · exact olderOptimalClause05Binary3Chunk5_checked c h5
  · exact olderOptimalClause05Binary3Chunk6_checked c h6
  · exact olderOptimalClause05Binary3Chunk7_checked c h7
  · exact olderOptimalClause05Binary3Chunk8_checked c h8
theorem olderOptimalClause05Binary3_support_list_exact :
    olderOptimalClause05Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary3Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary3_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary3Zeros olderOptimalClause05Binary3False
    olderOptimalClause05Binary3Certificates 4 (by decide) olderOptimalClause05Binary3_all_checked olderOptimalClause05Binary3_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
      · simp [olderOptimalClause05Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 8, 10, 12, 14}
def olderOptimalClause05Binary4False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩]
theorem olderOptimalClause05Binary4Chunk0_check :
    olderOptimalClause05Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk0 olderOptimalClause05Binary4Chunk0_check
def olderOptimalClause05Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩]
theorem olderOptimalClause05Binary4Chunk1_check :
    olderOptimalClause05Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk1 olderOptimalClause05Binary4Chunk1_check
def olderOptimalClause05Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem olderOptimalClause05Binary4Chunk2_check :
    olderOptimalClause05Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk2 olderOptimalClause05Binary4Chunk2_check
def olderOptimalClause05Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩]
theorem olderOptimalClause05Binary4Chunk3_check :
    olderOptimalClause05Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk3 olderOptimalClause05Binary4Chunk3_check
def olderOptimalClause05Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 1), (1, 6)], [(1, 0), (1, 5)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 6)], [(1, 12)]⟩]
theorem olderOptimalClause05Binary4Chunk4_check :
    olderOptimalClause05Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk4 olderOptimalClause05Binary4Chunk4_check
def olderOptimalClause05Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 5), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary4Chunk5_check :
    olderOptimalClause05Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk5 olderOptimalClause05Binary4Chunk5_check
def olderOptimalClause05Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary4Chunk6_check :
    olderOptimalClause05Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk6 olderOptimalClause05Binary4Chunk6_check
def olderOptimalClause05Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(2, 0), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary4Chunk7_check :
    olderOptimalClause05Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk7 olderOptimalClause05Binary4Chunk7_check
def olderOptimalClause05Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(2, 0), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 0), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(2, 0), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 10), (1, 14)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary4Chunk8_check :
    olderOptimalClause05Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False) = true := by decide
theorem olderOptimalClause05Binary4Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary4Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False olderOptimalClause05Binary4Chunk8 olderOptimalClause05Binary4Chunk8_check
def olderOptimalClause05Binary4Certificates : List TableSupportCertificate := olderOptimalClause05Binary4Chunk0 ++ (olderOptimalClause05Binary4Chunk1 ++ (olderOptimalClause05Binary4Chunk2 ++ (olderOptimalClause05Binary4Chunk3 ++ (olderOptimalClause05Binary4Chunk4 ++ (olderOptimalClause05Binary4Chunk5 ++ (olderOptimalClause05Binary4Chunk6 ++ (olderOptimalClause05Binary4Chunk7 ++ (olderOptimalClause05Binary4Chunk8))))))))
theorem olderOptimalClause05Binary4_all_checked : ∀ c ∈ olderOptimalClause05Binary4Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False := by
  intro c hc
  simp only [olderOptimalClause05Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary4Chunk0_checked c h0
  · exact olderOptimalClause05Binary4Chunk1_checked c h1
  · exact olderOptimalClause05Binary4Chunk2_checked c h2
  · exact olderOptimalClause05Binary4Chunk3_checked c h3
  · exact olderOptimalClause05Binary4Chunk4_checked c h4
  · exact olderOptimalClause05Binary4Chunk5_checked c h5
  · exact olderOptimalClause05Binary4Chunk6_checked c h6
  · exact olderOptimalClause05Binary4Chunk7_checked c h7
  · exact olderOptimalClause05Binary4Chunk8_checked c h8
theorem olderOptimalClause05Binary4_support_list_exact :
    olderOptimalClause05Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary4Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary4_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary4Zeros olderOptimalClause05Binary4False
    olderOptimalClause05Binary4Certificates 4 (by decide) olderOptimalClause05Binary4_all_checked olderOptimalClause05Binary4_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause05Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
      · simp [olderOptimalClause05Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 9, 11, 13, 15}
def olderOptimalClause05Binary5False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary5Chunk0_check :
    olderOptimalClause05Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk0 olderOptimalClause05Binary5Chunk0_check
def olderOptimalClause05Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩]
theorem olderOptimalClause05Binary5Chunk1_check :
    olderOptimalClause05Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk1 olderOptimalClause05Binary5Chunk1_check
def olderOptimalClause05Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary5Chunk2_check :
    olderOptimalClause05Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk2 olderOptimalClause05Binary5Chunk2_check
def olderOptimalClause05Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(1, 3), (1, 4), (-1, 9)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 6)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩]
theorem olderOptimalClause05Binary5Chunk3_check :
    olderOptimalClause05Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk3 olderOptimalClause05Binary5Chunk3_check
def olderOptimalClause05Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 1), (1, 4), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary5Chunk4_check :
    olderOptimalClause05Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk4 olderOptimalClause05Binary5Chunk4_check
def olderOptimalClause05Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 4), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 1), (1, 4), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(1, 3), (1, 4), (-1, 9)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 4), (-1, 9), (1, 11)]⟩]
theorem olderOptimalClause05Binary5Chunk5_check :
    olderOptimalClause05Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk5 olderOptimalClause05Binary5Chunk5_check
def olderOptimalClause05Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 7)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 3), (1, 4), (-1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(1, 3), (1, 4), (-1, 9)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 3), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 7), (1, 12)], [(1, 1), (1, 15)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩]
theorem olderOptimalClause05Binary5Chunk6_check :
    olderOptimalClause05Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk6 olderOptimalClause05Binary5Chunk6_check
def olderOptimalClause05Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 1), (1, 3), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary5Chunk7_check :
    olderOptimalClause05Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk7 olderOptimalClause05Binary5Chunk7_check
def olderOptimalClause05Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 1), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(2, 1), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(1, 1), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary5Chunk8_check :
    olderOptimalClause05Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False) = true := by decide
theorem olderOptimalClause05Binary5Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary5Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False olderOptimalClause05Binary5Chunk8 olderOptimalClause05Binary5Chunk8_check
def olderOptimalClause05Binary5Certificates : List TableSupportCertificate := olderOptimalClause05Binary5Chunk0 ++ (olderOptimalClause05Binary5Chunk1 ++ (olderOptimalClause05Binary5Chunk2 ++ (olderOptimalClause05Binary5Chunk3 ++ (olderOptimalClause05Binary5Chunk4 ++ (olderOptimalClause05Binary5Chunk5 ++ (olderOptimalClause05Binary5Chunk6 ++ (olderOptimalClause05Binary5Chunk7 ++ (olderOptimalClause05Binary5Chunk8))))))))
theorem olderOptimalClause05Binary5_all_checked : ∀ c ∈ olderOptimalClause05Binary5Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False := by
  intro c hc
  simp only [olderOptimalClause05Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary5Chunk0_checked c h0
  · exact olderOptimalClause05Binary5Chunk1_checked c h1
  · exact olderOptimalClause05Binary5Chunk2_checked c h2
  · exact olderOptimalClause05Binary5Chunk3_checked c h3
  · exact olderOptimalClause05Binary5Chunk4_checked c h4
  · exact olderOptimalClause05Binary5Chunk5_checked c h5
  · exact olderOptimalClause05Binary5Chunk6_checked c h6
  · exact olderOptimalClause05Binary5Chunk7_checked c h7
  · exact olderOptimalClause05Binary5Chunk8_checked c h8
theorem olderOptimalClause05Binary5_support_list_exact :
    olderOptimalClause05Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary5Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary5_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary5Zeros olderOptimalClause05Binary5False
    olderOptimalClause05Binary5Certificates 4 (by decide) olderOptimalClause05Binary5_all_checked olderOptimalClause05Binary5_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
      · simp [olderOptimalClause05Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 8, 10, 12, 14}
def olderOptimalClause05Binary6False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderOptimalClause05Binary6Chunk0_check :
    olderOptimalClause05Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk0 olderOptimalClause05Binary6Chunk0_check
def olderOptimalClause05Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩]
theorem olderOptimalClause05Binary6Chunk1_check :
    olderOptimalClause05Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk1 olderOptimalClause05Binary6Chunk1_check
def olderOptimalClause05Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩]
theorem olderOptimalClause05Binary6Chunk2_check :
    olderOptimalClause05Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk2 olderOptimalClause05Binary6Chunk2_check
def olderOptimalClause05Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 6)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩]
theorem olderOptimalClause05Binary6Chunk3_check :
    olderOptimalClause05Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk3 olderOptimalClause05Binary6Chunk3_check
def olderOptimalClause05Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 6)], [(-1, 1), (1, 4), (1, 10)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 6)], [(1, 12)]⟩]
theorem olderOptimalClause05Binary6Chunk4_check :
    olderOptimalClause05Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk4 olderOptimalClause05Binary6Chunk4_check
def olderOptimalClause05Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 4), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 10)]⟩]
theorem olderOptimalClause05Binary6Chunk5_check :
    olderOptimalClause05Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk5 olderOptimalClause05Binary6Chunk5_check
def olderOptimalClause05Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(-1, 1), (1, 3), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 1), (1, 3), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩]
theorem olderOptimalClause05Binary6Chunk6_check :
    olderOptimalClause05Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk6 olderOptimalClause05Binary6Chunk6_check
def olderOptimalClause05Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 10)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(2, 4), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary6Chunk7_check :
    olderOptimalClause05Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk7 olderOptimalClause05Binary6Chunk7_check
def olderOptimalClause05Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(2, 1), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 1), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(2, 1), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderOptimalClause05Binary6Chunk8_check :
    olderOptimalClause05Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False) = true := by decide
theorem olderOptimalClause05Binary6Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary6Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False olderOptimalClause05Binary6Chunk8 olderOptimalClause05Binary6Chunk8_check
def olderOptimalClause05Binary6Certificates : List TableSupportCertificate := olderOptimalClause05Binary6Chunk0 ++ (olderOptimalClause05Binary6Chunk1 ++ (olderOptimalClause05Binary6Chunk2 ++ (olderOptimalClause05Binary6Chunk3 ++ (olderOptimalClause05Binary6Chunk4 ++ (olderOptimalClause05Binary6Chunk5 ++ (olderOptimalClause05Binary6Chunk6 ++ (olderOptimalClause05Binary6Chunk7 ++ (olderOptimalClause05Binary6Chunk8))))))))
theorem olderOptimalClause05Binary6_all_checked : ∀ c ∈ olderOptimalClause05Binary6Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False := by
  intro c hc
  simp only [olderOptimalClause05Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary6Chunk0_checked c h0
  · exact olderOptimalClause05Binary6Chunk1_checked c h1
  · exact olderOptimalClause05Binary6Chunk2_checked c h2
  · exact olderOptimalClause05Binary6Chunk3_checked c h3
  · exact olderOptimalClause05Binary6Chunk4_checked c h4
  · exact olderOptimalClause05Binary6Chunk5_checked c h5
  · exact olderOptimalClause05Binary6Chunk6_checked c h6
  · exact olderOptimalClause05Binary6Chunk7_checked c h7
  · exact olderOptimalClause05Binary6Chunk8_checked c h8
theorem olderOptimalClause05Binary6_support_list_exact :
    olderOptimalClause05Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary6Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary6_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary6Zeros olderOptimalClause05Binary6False
    olderOptimalClause05Binary6Certificates 4 (by decide) olderOptimalClause05Binary6_all_checked olderOptimalClause05Binary6_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause05Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
      · simp [olderOptimalClause05Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause05Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 9, 11, 13, 15}
def olderOptimalClause05Binary7False : Finset (Fin 16) := {6, 7}
def olderOptimalClause05Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 6)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk0_check :
    olderOptimalClause05Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk0_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk0 olderOptimalClause05Binary7Chunk0_check
def olderOptimalClause05Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 6)], [(2, 0), (-1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk1_check :
    olderOptimalClause05Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk1_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk1 olderOptimalClause05Binary7Chunk1_check
def olderOptimalClause05Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk2_check :
    olderOptimalClause05Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk2_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk2 olderOptimalClause05Binary7Chunk2_check
def olderOptimalClause05Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 6)], [(1, 2), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 6)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 6)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩]
theorem olderOptimalClause05Binary7Chunk3_check :
    olderOptimalClause05Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk3_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk3 olderOptimalClause05Binary7Chunk3_check
def olderOptimalClause05Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 7)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 6)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 6)], [(1, 0), (1, 5), (-1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 6)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 7)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk4_check :
    olderOptimalClause05Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk4_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk4 olderOptimalClause05Binary7Chunk4_check
def olderOptimalClause05Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 5), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 6)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 6)], [(1, 0), (1, 5), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 7)], [(-1, 0), (1, 5), (1, 11)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 7)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary7Chunk5_check :
    olderOptimalClause05Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk5_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk5 olderOptimalClause05Binary7Chunk5_check
def olderOptimalClause05Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 2), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 6)], [(1, 0), (1, 2), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩]
theorem olderOptimalClause05Binary7Chunk6_check :
    olderOptimalClause05Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk6_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk6 olderOptimalClause05Binary7Chunk6_check
def olderOptimalClause05Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 2), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 6)], [(2, 0), (-1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 6)], [(1, 0), (1, 2), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 6)], [(1, 0), (1, 5), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 6)], [(1, 0), (1, 5), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk7_check :
    olderOptimalClause05Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk7_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk7 olderOptimalClause05Binary7Chunk7_check
def olderOptimalClause05Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 6)], [(2, 0), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 6)], [(2, 0), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 6)], [(2, 0), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 11), (1, 15)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 6)], [(2, 0), (-1, 5), (-1, 11), (1, 15)]⟩]
theorem olderOptimalClause05Binary7Chunk8_check :
    olderOptimalClause05Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False) = true := by decide
theorem olderOptimalClause05Binary7Chunk8_checked : ∀ c ∈ olderOptimalClause05Binary7Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False olderOptimalClause05Binary7Chunk8 olderOptimalClause05Binary7Chunk8_check
def olderOptimalClause05Binary7Certificates : List TableSupportCertificate := olderOptimalClause05Binary7Chunk0 ++ (olderOptimalClause05Binary7Chunk1 ++ (olderOptimalClause05Binary7Chunk2 ++ (olderOptimalClause05Binary7Chunk3 ++ (olderOptimalClause05Binary7Chunk4 ++ (olderOptimalClause05Binary7Chunk5 ++ (olderOptimalClause05Binary7Chunk6 ++ (olderOptimalClause05Binary7Chunk7 ++ (olderOptimalClause05Binary7Chunk8))))))))
theorem olderOptimalClause05Binary7_all_checked : ∀ c ∈ olderOptimalClause05Binary7Certificates, c.Checked fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False := by
  intro c hc
  simp only [olderOptimalClause05Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause05Binary7Chunk0_checked c h0
  · exact olderOptimalClause05Binary7Chunk1_checked c h1
  · exact olderOptimalClause05Binary7Chunk2_checked c h2
  · exact olderOptimalClause05Binary7Chunk3_checked c h3
  · exact olderOptimalClause05Binary7Chunk4_checked c h4
  · exact olderOptimalClause05Binary7Chunk5_checked c h5
  · exact olderOptimalClause05Binary7Chunk6_checked c h6
  · exact olderOptimalClause05Binary7Chunk7_checked c h7
  · exact olderOptimalClause05Binary7Chunk8_checked c h8
theorem olderOptimalClause05Binary7_support_list_exact :
    olderOptimalClause05Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause05Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause05Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause05Binary7Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause05Binary7_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause05Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause05Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause05Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause05Binary7Zeros olderOptimalClause05Binary7False
    olderOptimalClause05Binary7Certificates 4 (by decide) olderOptimalClause05Binary7_all_checked olderOptimalClause05Binary7_support_coverage q hn hz hb
  omega
theorem olderOptimalClause05Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause05Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause05Predicate henc false true true true (by decide)
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
      · simp [olderOptimalClause05Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderOptimalClause05_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    5 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderOptimalClause05Binary0_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary1_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary2_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary3_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary4_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary5_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary6_minimum_qubo_support q henc hw
  · exact olderOptimalClause05Binary7_minimum_qubo_support q henc hw
def olderOptimalClause05SelectedWitness (a b _c : Bool) : Bool := ternaryBinaryWitness true false false a b
def olderOptimalClause05SelectedLiteral (a b c s : Bool) : Int := bit b - bit a * bit b - bit b * bit s + bit a * bit s + bit c * bit s
def olderOptimalClause05SelectedTerms : List (QTerm 4) := [.linear 1 1,.product (-1) 0 1,.product (-1) 1 3,.product 1 0 3,.product 1 2 3]
def olderOptimalClause05SelectedQubo : Quadratic 4 := termsCompile olderOptimalClause05SelectedTerms
theorem olderOptimalClause05Selected_literal_correct (a b c s : Bool) :
    olderOptimalClause05SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause05SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderOptimalClause05Selected_literal_certificate :
    TernaryTableCertificate olderOptimalClause05SelectedLiteral olderOptimalClause05Predicate olderOptimalClause05SelectedWitness := by decide
theorem olderOptimalClause05Selected_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause05SelectedQubo) (ternaryTablePredicate olderOptimalClause05Predicate) :=
  ternary_table_encodes olderOptimalClause05Selected_literal_correct olderOptimalClause05Selected_literal_certificate
theorem olderOptimalClause05Selected_witness (a b c : Bool) (h : olderOptimalClause05Predicate a b c = true) :
    olderOptimalClause05SelectedQubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause05SelectedWitness a b c)) = 0 :=
  ternary_table_witness olderOptimalClause05Selected_literal_correct olderOptimalClause05Selected_literal_certificate a b c h
theorem olderOptimalClause05Selected_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause05SelectedLiteral olderOptimalClause05Predicate olderOptimalClause05SelectedWitness := by decide
theorem olderOptimalClause05Selected_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause05SelectedQubo)
      (fun x => if olderOptimalClause05Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderOptimalClause05Selected_literal_correct olderOptimalClause05Selected_unit_cost_certificate
theorem olderOptimalClause05Selected_metrics :
    quboSupportSize olderOptimalClause05SelectedQubo = 5 ∧ quboCoefficientBound olderOptimalClause05SelectedQubo = 1 ∧
      olderOptimalClause05SelectedQubo.constant = 0 ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderOptimalClause05SelectedQubo (tableNonconstantIndex i)) = 5 := by decide
theorem table_integer_support_eq_card (q : TableCoefficients) :
    olderSynthesisSupport (fun i : Fin 10 => q (tableNonconstantIndex i)) =
      ((tableVectorSupport q).card : Int) := by
  simp [olderSynthesisSupport, olderSynthesisSupportBit, tableVectorSupport, Finset.card_filter, Nat.cast_sum]
theorem olderOptimalClause05_source_binary_support_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboSupportSize olderOptimalClause05Qubo ≤ quboSupportSize q := by
  rw [olderOptimalClause05_coefficient_metrics.1]
  exact olderOptimalClause05_source_binary_support_lower_bound fa fb fs q henc hw
theorem olderOptimalClause05Selected_source_binary_support_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboSupportSize olderOptimalClause05SelectedQubo ≤ quboSupportSize q := by
  rw [olderOptimalClause05Selected_metrics.1]
  exact olderOptimalClause05_source_binary_support_lower_bound fa fb fs q henc hw
theorem olderOptimalClause05Selected_source_binary_magnitude_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboCoefficientBound olderOptimalClause05SelectedQubo ≤ quboCoefficientBound q := by
  rw [olderOptimalClause05Selected_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := olderOptimalClause05_source_binary_support_lower_bound fa fb fs q henc hw
  omega
theorem olderOptimalClause05Selected_source_binary_L1_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate))
    (hw : ∀ a b c, olderOptimalClause05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderOptimalClause05SelectedQubo (tableNonconstantIndex i)) ≤
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  rw [olderOptimalClause05Selected_metrics.2.2.2]
  have h := (older_synthesis_support_bounds (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))).2.2
  rw [table_integer_support_eq_card, fixed_table_vector_support_card] at h
  have hs := olderOptimalClause05_source_binary_support_lower_bound fa fb fs q henc hw
  omega
theorem olderOptimalClause05_full_original_and_selected_source_row :
    (∀ a b c s, olderOptimalClause05Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause05Literal a b c s) ∧
    TernaryTableCertificate olderOptimalClause05Literal olderOptimalClause05Predicate olderOptimalClause05Witness ∧
    RealizesCost (ternaryTableEnergy olderOptimalClause05Qubo) (fun x => if olderOptimalClause05Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderOptimalClause05Qubo = 5 ∧ quboCoefficientBound olderOptimalClause05Qubo = 2 ∧ olderOptimalClause05Qubo.constant = 0 ∧
    ternaryMinimumOneAuxiliary 247 ∧
    (∀ a b c s, olderOptimalClause05SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause05SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderOptimalClause05SelectedLiteral olderOptimalClause05Predicate olderOptimalClause05SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderOptimalClause05SelectedQubo) (fun x => if olderOptimalClause05Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderOptimalClause05SelectedQubo = 5 ∧ quboCoefficientBound olderOptimalClause05SelectedQubo = 1 ∧
    olderOptimalClause05SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderOptimalClause05SelectedQubo (tableNonconstantIndex i)) = 5 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause05Predicate) →
      (∀ a b c, olderOptimalClause05Predicate a b c = true →
        q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderOptimalClause05Qubo ≤ quboSupportSize q ∧
      quboSupportSize olderOptimalClause05SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderOptimalClause05SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderOptimalClause05SelectedQubo (tableNonconstantIndex i)) ≤
        olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderOptimalClause05_literal_correct, olderOptimalClause05_literal_certificate, olderOptimalClause05_realizes_unit_cost,
    olderOptimalClause05_coefficient_metrics.1, olderOptimalClause05_coefficient_metrics.2.1, olderOptimalClause05_coefficient_metrics.2.2,
    olderOptimalClause05_minimum_one_auxiliary, olderOptimalClause05Selected_literal_correct, olderOptimalClause05Selected_literal_certificate,
    olderOptimalClause05Selected_realizes_unit_cost, olderOptimalClause05Selected_metrics.1, olderOptimalClause05Selected_metrics.2.1,
    olderOptimalClause05Selected_metrics.2.2.1, olderOptimalClause05Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  exact ⟨olderOptimalClause05_source_binary_support_optimal fa fb fs q henc hw,
    olderOptimalClause05Selected_source_binary_support_optimal fa fb fs q henc hw,
    olderOptimalClause05Selected_source_binary_magnitude_optimal fa fb fs q henc hw,
    olderOptimalClause05Selected_source_binary_L1_optimal fa fb fs q henc hw⟩
end CryptoQUBO
