module
public import CryptoQUBO.FixedNimplyTableSupportRow3
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow4Zeros : Finset (Fin 16) := {0, 2, 4, 6, 11, 12, 14}
def fixedNimplyRow4False : Finset (Fin 16) := {8, 9}
def fixedNimplyRow4Chunk0 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk0_check :
    fixedNimplyRow4Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk0_checked : ∀ c ∈ fixedNimplyRow4Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk0 fixedNimplyRow4Chunk0_check

def fixedNimplyRow4Chunk1 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk1_check :
    fixedNimplyRow4Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk1_checked : ∀ c ∈ fixedNimplyRow4Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk1 fixedNimplyRow4Chunk1_check

def fixedNimplyRow4Chunk2 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk2_check :
    fixedNimplyRow4Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk2_checked : ∀ c ∈ fixedNimplyRow4Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk2 fixedNimplyRow4Chunk2_check

def fixedNimplyRow4Chunk3 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk3_check :
    fixedNimplyRow4Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk3_checked : ∀ c ∈ fixedNimplyRow4Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk3 fixedNimplyRow4Chunk3_check

def fixedNimplyRow4Chunk4 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk4_check :
    fixedNimplyRow4Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk4_checked : ∀ c ∈ fixedNimplyRow4Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk4 fixedNimplyRow4Chunk4_check

def fixedNimplyRow4Chunk5 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk5_check :
    fixedNimplyRow4Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk5_checked : ∀ c ∈ fixedNimplyRow4Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk5 fixedNimplyRow4Chunk5_check

def fixedNimplyRow4Chunk6 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk6_check :
    fixedNimplyRow4Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk6_checked : ∀ c ∈ fixedNimplyRow4Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk6 fixedNimplyRow4Chunk6_check

def fixedNimplyRow4Chunk7 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk7_check :
    fixedNimplyRow4Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk7_checked : ∀ c ∈ fixedNimplyRow4Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk7 fixedNimplyRow4Chunk7_check

def fixedNimplyRow4Chunk8 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk8_check :
    fixedNimplyRow4Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk8_checked : ∀ c ∈ fixedNimplyRow4Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk8 fixedNimplyRow4Chunk8_check

def fixedNimplyRow4Chunk9 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk9_check :
    fixedNimplyRow4Chunk9.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk9_checked : ∀ c ∈ fixedNimplyRow4Chunk9, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk9 fixedNimplyRow4Chunk9_check

def fixedNimplyRow4Chunk10 : List TableSupportCertificate := [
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
theorem fixedNimplyRow4Chunk10_check :
    fixedNimplyRow4Chunk10.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False) = true := by decide
theorem fixedNimplyRow4Chunk10_checked : ∀ c ∈ fixedNimplyRow4Chunk10, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False fixedNimplyRow4Chunk10 fixedNimplyRow4Chunk10_check

def fixedNimplyRow4Certificates : List TableSupportCertificate := fixedNimplyRow4Chunk0 ++ (fixedNimplyRow4Chunk1 ++ (fixedNimplyRow4Chunk2 ++ (fixedNimplyRow4Chunk3 ++ (fixedNimplyRow4Chunk4 ++ (fixedNimplyRow4Chunk5 ++ (fixedNimplyRow4Chunk6 ++ (fixedNimplyRow4Chunk7 ++ (fixedNimplyRow4Chunk8 ++ (fixedNimplyRow4Chunk9 ++ (fixedNimplyRow4Chunk10))))))))))
theorem fixedNimplyRow4_all_checked : ∀ c ∈ fixedNimplyRow4Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False := by
  intro c hc
  simp only [fixedNimplyRow4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact fixedNimplyRow4Chunk0_checked c h0
  · exact fixedNimplyRow4Chunk1_checked c h1
  · exact fixedNimplyRow4Chunk2_checked c h2
  · exact fixedNimplyRow4Chunk3_checked c h3
  · exact fixedNimplyRow4Chunk4_checked c h4
  · exact fixedNimplyRow4Chunk5_checked c h5
  · exact fixedNimplyRow4Chunk6_checked c h6
  · exact fixedNimplyRow4Chunk7_checked c h7
  · exact fixedNimplyRow4Chunk8_checked c h8
  · exact fixedNimplyRow4Chunk9_checked c h9
  · exact fixedNimplyRow4Chunk10_checked c h10
def fixedNimplyRow4SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3, 4},
  {0, 1, 2, 3, 5},
  {0, 1, 2, 3, 6},
  {0, 1, 2, 3, 7},
  {0, 1, 2, 3, 8},
  {0, 1, 2, 3, 9},
  {0, 1, 2, 4, 5},
  {0, 1, 2, 4, 6},
  {0, 1, 2, 4, 7},
  {0, 1, 2, 4, 8},
  {0, 1, 2, 4, 9},
  {0, 1, 2, 5, 6},
  {0, 1, 2, 5, 7},
  {0, 1, 2, 5, 8},
  {0, 1, 2, 5, 9},
  {0, 1, 2, 6, 7},
  {0, 1, 2, 6, 8},
  {0, 1, 2, 6, 9},
  {0, 1, 2, 7, 8},
  {0, 1, 2, 7, 9},
  {0, 1, 2, 8, 9},
  {0, 1, 3, 4, 5},
  {0, 1, 3, 4, 6},
  {0, 1, 3, 4, 7},
  {0, 1, 3, 4, 8},
  {0, 1, 3, 4, 9},
  {0, 1, 3, 5, 6},
  {0, 1, 3, 5, 7},
  {0, 1, 3, 5, 8},
  {0, 1, 3, 5, 9},
  {0, 1, 3, 6, 7},
  {0, 1, 3, 6, 8},
  {0, 1, 3, 6, 9},
  {0, 1, 3, 7, 8},
  {0, 1, 3, 7, 9},
  {0, 1, 3, 8, 9},
  {0, 1, 4, 5, 6},
  {0, 1, 4, 5, 7},
  {0, 1, 4, 5, 8},
  {0, 1, 4, 5, 9},
  {0, 1, 4, 6, 7},
  {0, 1, 4, 6, 8},
  {0, 1, 4, 6, 9},
  {0, 1, 4, 7, 8},
  {0, 1, 4, 7, 9},
  {0, 1, 4, 8, 9},
  {0, 1, 5, 6, 7},
  {0, 1, 5, 6, 8},
  {0, 1, 5, 6, 9},
  {0, 1, 5, 7, 8},
  {0, 1, 5, 7, 9},
  {0, 1, 5, 8, 9},
  {0, 1, 6, 7, 8},
  {0, 1, 6, 7, 9},
  {0, 1, 6, 8, 9},
  {0, 1, 7, 8, 9},
  {0, 2, 3, 4, 5},
  {0, 2, 3, 4, 6},
  {0, 2, 3, 4, 7},
  {0, 2, 3, 4, 8},
  {0, 2, 3, 4, 9},
  {0, 2, 3, 5, 6},
  {0, 2, 3, 5, 7},
  {0, 2, 3, 5, 8},
  {0, 2, 3, 5, 9},
  {0, 2, 3, 6, 7},
  {0, 2, 3, 6, 8},
  {0, 2, 3, 6, 9},
  {0, 2, 3, 7, 8},
  {0, 2, 3, 7, 9},
  {0, 2, 3, 8, 9},
  {0, 2, 4, 5, 6},
  {0, 2, 4, 5, 7},
  {0, 2, 4, 5, 8},
  {0, 2, 4, 5, 9},
  {0, 2, 4, 6, 7},
  {0, 2, 4, 6, 8},
  {0, 2, 4, 6, 9},
  {0, 2, 4, 7, 8},
  {0, 2, 4, 7, 9},
  {0, 2, 4, 8, 9},
  {0, 2, 5, 6, 7},
  {0, 2, 5, 6, 8},
  {0, 2, 5, 6, 9},
  {0, 2, 5, 7, 8},
  {0, 2, 5, 7, 9},
  {0, 2, 5, 8, 9},
  {0, 2, 6, 7, 8},
  {0, 2, 6, 7, 9},
  {0, 2, 6, 8, 9},
  {0, 2, 7, 8, 9},
  {0, 3, 4, 5, 6},
  {0, 3, 4, 5, 7},
  {0, 3, 4, 5, 8},
  {0, 3, 4, 5, 9},
  {0, 3, 4, 6, 7},
  {0, 3, 4, 6, 8},
  {0, 3, 4, 6, 9},
  {0, 3, 4, 7, 8},
  {0, 3, 4, 7, 9},
  {0, 3, 4, 8, 9},
  {0, 3, 5, 6, 7},
  {0, 3, 5, 6, 8},
  {0, 3, 5, 6, 9},
  {0, 3, 5, 7, 8},
  {0, 3, 5, 7, 9},
  {0, 3, 5, 8, 9},
  {0, 3, 6, 7, 8},
  {0, 3, 6, 7, 9},
  {0, 3, 6, 8, 9},
  {0, 3, 7, 8, 9},
  {0, 4, 5, 6, 7},
  {0, 4, 5, 6, 8},
  {0, 4, 5, 6, 9},
  {0, 4, 5, 7, 8},
  {0, 4, 5, 7, 9},
  {0, 4, 5, 8, 9},
  {0, 4, 6, 7, 8},
  {0, 4, 6, 7, 9},
  {0, 4, 6, 8, 9},
  {0, 4, 7, 8, 9},
  {0, 5, 6, 7, 8},
  {0, 5, 6, 7, 9},
  {0, 5, 6, 8, 9},
  {0, 5, 7, 8, 9},
  {0, 6, 7, 8, 9},
  {1, 2, 3, 4, 5},
  {1, 2, 3, 4, 6},
  {1, 2, 3, 4, 7},
  {1, 2, 3, 4, 8},
  {1, 2, 3, 4, 9},
  {1, 2, 3, 5, 6},
  {1, 2, 3, 5, 7},
  {1, 2, 3, 5, 8},
  {1, 2, 3, 5, 9},
  {1, 2, 3, 6, 7},
  {1, 2, 3, 6, 8},
  {1, 2, 3, 6, 9},
  {1, 2, 3, 7, 8},
  {1, 2, 3, 7, 9},
  {1, 2, 3, 8, 9},
  {1, 2, 4, 5, 6},
  {1, 2, 4, 5, 7},
  {1, 2, 4, 5, 8},
  {1, 2, 4, 5, 9},
  {1, 2, 4, 6, 7},
  {1, 2, 4, 6, 8},
  {1, 2, 4, 6, 9},
  {1, 2, 4, 7, 8},
  {1, 2, 4, 7, 9},
  {1, 2, 4, 8, 9},
  {1, 2, 5, 6, 7},
  {1, 2, 5, 6, 8},
  {1, 2, 5, 6, 9},
  {1, 2, 5, 7, 8},
  {1, 2, 5, 7, 9},
  {1, 2, 5, 8, 9},
  {1, 2, 6, 7, 8},
  {1, 2, 6, 7, 9},
  {1, 2, 6, 8, 9},
  {1, 2, 7, 8, 9},
  {1, 3, 4, 5, 6},
  {1, 3, 4, 5, 7},
  {1, 3, 4, 5, 8},
  {1, 3, 4, 5, 9},
  {1, 3, 4, 6, 7},
  {1, 3, 4, 6, 8},
  {1, 3, 4, 6, 9},
  {1, 3, 4, 7, 8},
  {1, 3, 4, 7, 9},
  {1, 3, 4, 8, 9},
  {1, 3, 5, 6, 7},
  {1, 3, 5, 6, 8},
  {1, 3, 5, 6, 9},
  {1, 3, 5, 7, 8},
  {1, 3, 5, 7, 9},
  {1, 3, 5, 8, 9},
  {1, 3, 6, 7, 8},
  {1, 3, 6, 7, 9},
  {1, 3, 6, 8, 9},
  {1, 3, 7, 8, 9},
  {1, 4, 5, 6, 7},
  {1, 4, 5, 6, 8},
  {1, 4, 5, 6, 9},
  {1, 4, 5, 7, 8},
  {1, 4, 5, 7, 9},
  {1, 4, 5, 8, 9},
  {1, 4, 6, 7, 8},
  {1, 4, 6, 7, 9},
  {1, 4, 6, 8, 9},
  {1, 4, 7, 8, 9},
  {1, 5, 6, 7, 8},
  {1, 5, 6, 7, 9},
  {1, 5, 6, 8, 9},
  {1, 5, 7, 8, 9},
  {1, 6, 7, 8, 9},
  {2, 3, 4, 5, 6},
  {2, 3, 4, 5, 7},
  {2, 3, 4, 5, 8},
  {2, 3, 4, 5, 9},
  {2, 3, 4, 6, 7},
  {2, 3, 4, 6, 8},
  {2, 3, 4, 6, 9},
  {2, 3, 4, 7, 8},
  {2, 3, 4, 7, 9},
  {2, 3, 4, 8, 9},
  {2, 3, 5, 6, 7},
  {2, 3, 5, 6, 8},
  {2, 3, 5, 6, 9},
  {2, 3, 5, 7, 8},
  {2, 3, 5, 7, 9},
  {2, 3, 5, 8, 9},
  {2, 3, 6, 7, 8},
  {2, 3, 6, 7, 9},
  {2, 3, 6, 8, 9},
  {2, 3, 7, 8, 9},
  {2, 4, 5, 6, 7},
  {2, 4, 5, 6, 8},
  {2, 4, 5, 6, 9},
  {2, 4, 5, 7, 8},
  {2, 4, 5, 7, 9},
  {2, 4, 5, 8, 9},
  {2, 4, 6, 7, 8},
  {2, 4, 6, 7, 9},
  {2, 4, 6, 8, 9},
  {2, 4, 7, 8, 9},
  {2, 5, 6, 7, 8},
  {2, 5, 6, 7, 9},
  {2, 5, 6, 8, 9},
  {2, 5, 7, 8, 9},
  {2, 6, 7, 8, 9},
  {3, 4, 5, 6, 7},
  {3, 4, 5, 6, 8},
  {3, 4, 5, 6, 9},
  {3, 4, 5, 7, 8},
  {3, 4, 5, 7, 9},
  {3, 4, 5, 8, 9},
  {3, 4, 6, 7, 8},
  {3, 4, 6, 7, 9},
  {3, 4, 6, 8, 9},
  {3, 4, 7, 8, 9},
  {3, 5, 6, 7, 8},
  {3, 5, 6, 7, 9},
  {3, 5, 6, 8, 9},
  {3, 5, 7, 8, 9},
  {3, 6, 7, 8, 9},
  {4, 5, 6, 7, 8},
  {4, 5, 6, 7, 9},
  {4, 5, 6, 8, 9},
  {4, 5, 7, 8, 9},
  {4, 6, 7, 8, 9},
  {5, 6, 7, 8, 9}]
theorem fixedNimplyRow4_support_list_exact : fixedNimplyRow4Certificates.map TableSupportCertificate.support = fixedNimplyRow4SupportList := by rfl
theorem fixedNimplyRow4_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow4SupportList 5 = true := by decide
theorem fixedNimplyRow4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 →
      ∃ c ∈ fixedNimplyRow4Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow4Certificates fixedNimplyRow4SupportList 5 fixedNimplyRow4_support_list_exact fixedNimplyRow4_coverage_check
theorem fixedNimplyRow4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow4Zeros fixedNimplyRow4False
    fixedNimplyRow4Certificates 5 (by decide) fixedNimplyRow4_all_checked
    fixedNimplyRow4_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
