module
public import CryptoQUBO.FixedNimplyTableSupportRow5
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow6Zeros : Finset (Fin 16) := {0, 2, 4, 6, 9, 12, 14}
def fixedNimplyRow6False : Finset (Fin 16) := {10, 11}
def fixedNimplyRow6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 10)], [(1, 2), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 10)], [(1, 2), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩]
theorem fixedNimplyRow6Chunk0_check :
    fixedNimplyRow6Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk0_checked : ∀ c ∈ fixedNimplyRow6Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk0 fixedNimplyRow6Chunk0_check

def fixedNimplyRow6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩]
theorem fixedNimplyRow6Chunk1_check :
    fixedNimplyRow6Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk1_checked : ∀ c ∈ fixedNimplyRow6Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk1 fixedNimplyRow6Chunk1_check

def fixedNimplyRow6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 1), (1, 10)], [(1, 0), (1, 9)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 10)], [(1, 9)]⟩]
theorem fixedNimplyRow6Chunk2_check :
    fixedNimplyRow6Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk2_checked : ∀ c ∈ fixedNimplyRow6Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk2 fixedNimplyRow6Chunk2_check

def fixedNimplyRow6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩]
theorem fixedNimplyRow6Chunk3_check :
    fixedNimplyRow6Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk3_checked : ∀ c ∈ fixedNimplyRow6Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk3 fixedNimplyRow6Chunk3_check

def fixedNimplyRow6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 10)], [(1, 0)]⟩]
theorem fixedNimplyRow6Chunk4_check :
    fixedNimplyRow6Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk4_checked : ∀ c ∈ fixedNimplyRow6Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk4 fixedNimplyRow6Chunk4_check

def fixedNimplyRow6Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 10)], [(1, 0), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 10)], [(1, 2)]⟩]
theorem fixedNimplyRow6Chunk5_check :
    fixedNimplyRow6Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk5_checked : ∀ c ∈ fixedNimplyRow6Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk5 fixedNimplyRow6Chunk5_check

def fixedNimplyRow6Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 10)], [(1, 0), (1, 2), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩]
theorem fixedNimplyRow6Chunk6_check :
    fixedNimplyRow6Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk6_checked : ∀ c ∈ fixedNimplyRow6Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk6 fixedNimplyRow6Chunk6_check

def fixedNimplyRow6Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 10)], [(2, 0), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 10)], [(1, 14)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩]
theorem fixedNimplyRow6Chunk7_check :
    fixedNimplyRow6Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk7_checked : ∀ c ∈ fixedNimplyRow6Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk7 fixedNimplyRow6Chunk7_check

def fixedNimplyRow6Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 10)], [(2, 0), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 10)], [(2, 0), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 10)], [(2, 0), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 10)], [(1, 0), (-1, 6), (1, 14)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩]
theorem fixedNimplyRow6Chunk8_check :
    fixedNimplyRow6Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False) = true := by decide
theorem fixedNimplyRow6Chunk8_checked : ∀ c ∈ fixedNimplyRow6Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False fixedNimplyRow6Chunk8 fixedNimplyRow6Chunk8_check

def fixedNimplyRow6Certificates : List TableSupportCertificate := fixedNimplyRow6Chunk0 ++ (fixedNimplyRow6Chunk1 ++ (fixedNimplyRow6Chunk2 ++ (fixedNimplyRow6Chunk3 ++ (fixedNimplyRow6Chunk4 ++ (fixedNimplyRow6Chunk5 ++ (fixedNimplyRow6Chunk6 ++ (fixedNimplyRow6Chunk7 ++ (fixedNimplyRow6Chunk8))))))))
theorem fixedNimplyRow6_all_checked : ∀ c ∈ fixedNimplyRow6Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False := by
  intro c hc
  simp only [fixedNimplyRow6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact fixedNimplyRow6Chunk0_checked c h0
  · exact fixedNimplyRow6Chunk1_checked c h1
  · exact fixedNimplyRow6Chunk2_checked c h2
  · exact fixedNimplyRow6Chunk3_checked c h3
  · exact fixedNimplyRow6Chunk4_checked c h4
  · exact fixedNimplyRow6Chunk5_checked c h5
  · exact fixedNimplyRow6Chunk6_checked c h6
  · exact fixedNimplyRow6Chunk7_checked c h7
  · exact fixedNimplyRow6Chunk8_checked c h8
def fixedNimplyRow6SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3},
  {0, 1, 2, 4},
  {0, 1, 2, 5},
  {0, 1, 2, 6},
  {0, 1, 2, 7},
  {0, 1, 2, 8},
  {0, 1, 2, 9},
  {0, 1, 3, 4},
  {0, 1, 3, 5},
  {0, 1, 3, 6},
  {0, 1, 3, 7},
  {0, 1, 3, 8},
  {0, 1, 3, 9},
  {0, 1, 4, 5},
  {0, 1, 4, 6},
  {0, 1, 4, 7},
  {0, 1, 4, 8},
  {0, 1, 4, 9},
  {0, 1, 5, 6},
  {0, 1, 5, 7},
  {0, 1, 5, 8},
  {0, 1, 5, 9},
  {0, 1, 6, 7},
  {0, 1, 6, 8},
  {0, 1, 6, 9},
  {0, 1, 7, 8},
  {0, 1, 7, 9},
  {0, 1, 8, 9},
  {0, 2, 3, 4},
  {0, 2, 3, 5},
  {0, 2, 3, 6},
  {0, 2, 3, 7},
  {0, 2, 3, 8},
  {0, 2, 3, 9},
  {0, 2, 4, 5},
  {0, 2, 4, 6},
  {0, 2, 4, 7},
  {0, 2, 4, 8},
  {0, 2, 4, 9},
  {0, 2, 5, 6},
  {0, 2, 5, 7},
  {0, 2, 5, 8},
  {0, 2, 5, 9},
  {0, 2, 6, 7},
  {0, 2, 6, 8},
  {0, 2, 6, 9},
  {0, 2, 7, 8},
  {0, 2, 7, 9},
  {0, 2, 8, 9},
  {0, 3, 4, 5},
  {0, 3, 4, 6},
  {0, 3, 4, 7},
  {0, 3, 4, 8},
  {0, 3, 4, 9},
  {0, 3, 5, 6},
  {0, 3, 5, 7},
  {0, 3, 5, 8},
  {0, 3, 5, 9},
  {0, 3, 6, 7},
  {0, 3, 6, 8},
  {0, 3, 6, 9},
  {0, 3, 7, 8},
  {0, 3, 7, 9},
  {0, 3, 8, 9},
  {0, 4, 5, 6},
  {0, 4, 5, 7},
  {0, 4, 5, 8},
  {0, 4, 5, 9},
  {0, 4, 6, 7},
  {0, 4, 6, 8},
  {0, 4, 6, 9},
  {0, 4, 7, 8},
  {0, 4, 7, 9},
  {0, 4, 8, 9},
  {0, 5, 6, 7},
  {0, 5, 6, 8},
  {0, 5, 6, 9},
  {0, 5, 7, 8},
  {0, 5, 7, 9},
  {0, 5, 8, 9},
  {0, 6, 7, 8},
  {0, 6, 7, 9},
  {0, 6, 8, 9},
  {0, 7, 8, 9},
  {1, 2, 3, 4},
  {1, 2, 3, 5},
  {1, 2, 3, 6},
  {1, 2, 3, 7},
  {1, 2, 3, 8},
  {1, 2, 3, 9},
  {1, 2, 4, 5},
  {1, 2, 4, 6},
  {1, 2, 4, 7},
  {1, 2, 4, 8},
  {1, 2, 4, 9},
  {1, 2, 5, 6},
  {1, 2, 5, 7},
  {1, 2, 5, 8},
  {1, 2, 5, 9},
  {1, 2, 6, 7},
  {1, 2, 6, 8},
  {1, 2, 6, 9},
  {1, 2, 7, 8},
  {1, 2, 7, 9},
  {1, 2, 8, 9},
  {1, 3, 4, 5},
  {1, 3, 4, 6},
  {1, 3, 4, 7},
  {1, 3, 4, 8},
  {1, 3, 4, 9},
  {1, 3, 5, 6},
  {1, 3, 5, 7},
  {1, 3, 5, 8},
  {1, 3, 5, 9},
  {1, 3, 6, 7},
  {1, 3, 6, 8},
  {1, 3, 6, 9},
  {1, 3, 7, 8},
  {1, 3, 7, 9},
  {1, 3, 8, 9},
  {1, 4, 5, 6},
  {1, 4, 5, 7},
  {1, 4, 5, 8},
  {1, 4, 5, 9},
  {1, 4, 6, 7},
  {1, 4, 6, 8},
  {1, 4, 6, 9},
  {1, 4, 7, 8},
  {1, 4, 7, 9},
  {1, 4, 8, 9},
  {1, 5, 6, 7},
  {1, 5, 6, 8},
  {1, 5, 6, 9},
  {1, 5, 7, 8},
  {1, 5, 7, 9},
  {1, 5, 8, 9},
  {1, 6, 7, 8},
  {1, 6, 7, 9},
  {1, 6, 8, 9},
  {1, 7, 8, 9},
  {2, 3, 4, 5},
  {2, 3, 4, 6},
  {2, 3, 4, 7},
  {2, 3, 4, 8},
  {2, 3, 4, 9},
  {2, 3, 5, 6},
  {2, 3, 5, 7},
  {2, 3, 5, 8},
  {2, 3, 5, 9},
  {2, 3, 6, 7},
  {2, 3, 6, 8},
  {2, 3, 6, 9},
  {2, 3, 7, 8},
  {2, 3, 7, 9},
  {2, 3, 8, 9},
  {2, 4, 5, 6},
  {2, 4, 5, 7},
  {2, 4, 5, 8},
  {2, 4, 5, 9},
  {2, 4, 6, 7},
  {2, 4, 6, 8},
  {2, 4, 6, 9},
  {2, 4, 7, 8},
  {2, 4, 7, 9},
  {2, 4, 8, 9},
  {2, 5, 6, 7},
  {2, 5, 6, 8},
  {2, 5, 6, 9},
  {2, 5, 7, 8},
  {2, 5, 7, 9},
  {2, 5, 8, 9},
  {2, 6, 7, 8},
  {2, 6, 7, 9},
  {2, 6, 8, 9},
  {2, 7, 8, 9},
  {3, 4, 5, 6},
  {3, 4, 5, 7},
  {3, 4, 5, 8},
  {3, 4, 5, 9},
  {3, 4, 6, 7},
  {3, 4, 6, 8},
  {3, 4, 6, 9},
  {3, 4, 7, 8},
  {3, 4, 7, 9},
  {3, 4, 8, 9},
  {3, 5, 6, 7},
  {3, 5, 6, 8},
  {3, 5, 6, 9},
  {3, 5, 7, 8},
  {3, 5, 7, 9},
  {3, 5, 8, 9},
  {3, 6, 7, 8},
  {3, 6, 7, 9},
  {3, 6, 8, 9},
  {3, 7, 8, 9},
  {4, 5, 6, 7},
  {4, 5, 6, 8},
  {4, 5, 6, 9},
  {4, 5, 7, 8},
  {4, 5, 7, 9},
  {4, 5, 8, 9},
  {4, 6, 7, 8},
  {4, 6, 7, 9},
  {4, 6, 8, 9},
  {4, 7, 8, 9},
  {5, 6, 7, 8},
  {5, 6, 7, 9},
  {5, 6, 8, 9},
  {5, 7, 8, 9},
  {6, 7, 8, 9}]
theorem fixedNimplyRow6_support_list_exact : fixedNimplyRow6Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem fixedNimplyRow6_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow6SupportList 4 = true := by decide
theorem fixedNimplyRow6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 →
      ∃ c ∈ fixedNimplyRow6Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow6Certificates fixedNimplyRow6SupportList 4 fixedNimplyRow6_support_list_exact fixedNimplyRow6_coverage_check
theorem fixedNimplyRow6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow6Zeros fixedNimplyRow6False
    fixedNimplyRow6Certificates 4 (by decide) fixedNimplyRow6_all_checked
    fixedNimplyRow6_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
