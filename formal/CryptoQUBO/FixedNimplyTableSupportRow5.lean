module
public import CryptoQUBO.FixedNimplyTableSupportRow4
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow5Zeros : Finset (Fin 16) := {0, 2, 4, 9, 11, 12, 14}
def fixedNimplyRow5False : Finset (Fin 16) := {6, 7}
def fixedNimplyRow5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk0_check :
    fixedNimplyRow5Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk0_checked : ∀ c ∈ fixedNimplyRow5Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk0 fixedNimplyRow5Chunk0_check

def fixedNimplyRow5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7, 8}, [(1, 6)], [(1, 2), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩]
theorem fixedNimplyRow5Chunk1_check :
    fixedNimplyRow5Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk1_checked : ∀ c ∈ fixedNimplyRow5Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk1 fixedNimplyRow5Chunk1_check

def fixedNimplyRow5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk2_check :
    fixedNimplyRow5Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk2_checked : ∀ c ∈ fixedNimplyRow5Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk2 fixedNimplyRow5Chunk2_check

def fixedNimplyRow5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 7}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩]
theorem fixedNimplyRow5Chunk3_check :
    fixedNimplyRow5Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk3_checked : ∀ c ∈ fixedNimplyRow5Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk3 fixedNimplyRow5Chunk3_check

def fixedNimplyRow5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 10)], [(2, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk4_check :
    fixedNimplyRow5Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk4_checked : ∀ c ∈ fixedNimplyRow5Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk4 fixedNimplyRow5Chunk4_check

def fixedNimplyRow5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 0), (1, 9), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩]
theorem fixedNimplyRow5Chunk5_check :
    fixedNimplyRow5Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk5_checked : ∀ c ∈ fixedNimplyRow5Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk5 fixedNimplyRow5Chunk5_check

def fixedNimplyRow5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7}, [(1, 6)], [(-1, 0), (1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 4), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk6_check :
    fixedNimplyRow5Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk6_checked : ∀ c ∈ fixedNimplyRow5Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk6 fixedNimplyRow5Chunk6_check

def fixedNimplyRow5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk7_check :
    fixedNimplyRow5Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk7_checked : ∀ c ∈ fixedNimplyRow5Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk7 fixedNimplyRow5Chunk7_check

def fixedNimplyRow5Chunk8 : List TableSupportCertificate := [
  ⟨{2, 3, 5, 6, 7, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 0), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩]
theorem fixedNimplyRow5Chunk8_check :
    fixedNimplyRow5Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False) = true := by decide
theorem fixedNimplyRow5Chunk8_checked : ∀ c ∈ fixedNimplyRow5Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False fixedNimplyRow5Chunk8 fixedNimplyRow5Chunk8_check

def fixedNimplyRow5Certificates : List TableSupportCertificate := fixedNimplyRow5Chunk0 ++ (fixedNimplyRow5Chunk1 ++ (fixedNimplyRow5Chunk2 ++ (fixedNimplyRow5Chunk3 ++ (fixedNimplyRow5Chunk4 ++ (fixedNimplyRow5Chunk5 ++ (fixedNimplyRow5Chunk6 ++ (fixedNimplyRow5Chunk7 ++ (fixedNimplyRow5Chunk8))))))))
theorem fixedNimplyRow5_all_checked : ∀ c ∈ fixedNimplyRow5Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False := by
  intro c hc
  simp only [fixedNimplyRow5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact fixedNimplyRow5Chunk0_checked c h0
  · exact fixedNimplyRow5Chunk1_checked c h1
  · exact fixedNimplyRow5Chunk2_checked c h2
  · exact fixedNimplyRow5Chunk3_checked c h3
  · exact fixedNimplyRow5Chunk4_checked c h4
  · exact fixedNimplyRow5Chunk5_checked c h5
  · exact fixedNimplyRow5Chunk6_checked c h6
  · exact fixedNimplyRow5Chunk7_checked c h7
  · exact fixedNimplyRow5Chunk8_checked c h8
def fixedNimplyRow5SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3, 4, 5},
  {0, 1, 2, 3, 4, 6},
  {0, 1, 2, 3, 4, 7},
  {0, 1, 2, 3, 4, 8},
  {0, 1, 2, 3, 4, 9},
  {0, 1, 2, 3, 5, 6},
  {0, 1, 2, 3, 5, 7},
  {0, 1, 2, 3, 5, 8},
  {0, 1, 2, 3, 5, 9},
  {0, 1, 2, 3, 6, 7},
  {0, 1, 2, 3, 6, 8},
  {0, 1, 2, 3, 6, 9},
  {0, 1, 2, 3, 7, 8},
  {0, 1, 2, 3, 7, 9},
  {0, 1, 2, 3, 8, 9},
  {0, 1, 2, 4, 5, 6},
  {0, 1, 2, 4, 5, 7},
  {0, 1, 2, 4, 5, 8},
  {0, 1, 2, 4, 5, 9},
  {0, 1, 2, 4, 6, 7},
  {0, 1, 2, 4, 6, 8},
  {0, 1, 2, 4, 6, 9},
  {0, 1, 2, 4, 7, 8},
  {0, 1, 2, 4, 7, 9},
  {0, 1, 2, 4, 8, 9},
  {0, 1, 2, 5, 6, 7},
  {0, 1, 2, 5, 6, 8},
  {0, 1, 2, 5, 6, 9},
  {0, 1, 2, 5, 7, 8},
  {0, 1, 2, 5, 7, 9},
  {0, 1, 2, 5, 8, 9},
  {0, 1, 2, 6, 7, 8},
  {0, 1, 2, 6, 7, 9},
  {0, 1, 2, 6, 8, 9},
  {0, 1, 2, 7, 8, 9},
  {0, 1, 3, 4, 5, 6},
  {0, 1, 3, 4, 5, 7},
  {0, 1, 3, 4, 5, 8},
  {0, 1, 3, 4, 5, 9},
  {0, 1, 3, 4, 6, 7},
  {0, 1, 3, 4, 6, 8},
  {0, 1, 3, 4, 6, 9},
  {0, 1, 3, 4, 7, 8},
  {0, 1, 3, 4, 7, 9},
  {0, 1, 3, 4, 8, 9},
  {0, 1, 3, 5, 6, 7},
  {0, 1, 3, 5, 6, 8},
  {0, 1, 3, 5, 6, 9},
  {0, 1, 3, 5, 7, 8},
  {0, 1, 3, 5, 7, 9},
  {0, 1, 3, 5, 8, 9},
  {0, 1, 3, 6, 7, 8},
  {0, 1, 3, 6, 7, 9},
  {0, 1, 3, 6, 8, 9},
  {0, 1, 3, 7, 8, 9},
  {0, 1, 4, 5, 6, 7},
  {0, 1, 4, 5, 6, 8},
  {0, 1, 4, 5, 6, 9},
  {0, 1, 4, 5, 7, 8},
  {0, 1, 4, 5, 7, 9},
  {0, 1, 4, 5, 8, 9},
  {0, 1, 4, 6, 7, 8},
  {0, 1, 4, 6, 7, 9},
  {0, 1, 4, 6, 8, 9},
  {0, 1, 4, 7, 8, 9},
  {0, 1, 5, 6, 7, 8},
  {0, 1, 5, 6, 7, 9},
  {0, 1, 5, 6, 8, 9},
  {0, 1, 5, 7, 8, 9},
  {0, 1, 6, 7, 8, 9},
  {0, 2, 3, 4, 5, 6},
  {0, 2, 3, 4, 5, 7},
  {0, 2, 3, 4, 5, 8},
  {0, 2, 3, 4, 5, 9},
  {0, 2, 3, 4, 6, 7},
  {0, 2, 3, 4, 6, 8},
  {0, 2, 3, 4, 6, 9},
  {0, 2, 3, 4, 7, 8},
  {0, 2, 3, 4, 7, 9},
  {0, 2, 3, 4, 8, 9},
  {0, 2, 3, 5, 6, 7},
  {0, 2, 3, 5, 6, 8},
  {0, 2, 3, 5, 6, 9},
  {0, 2, 3, 5, 7, 8},
  {0, 2, 3, 5, 7, 9},
  {0, 2, 3, 5, 8, 9},
  {0, 2, 3, 6, 7, 8},
  {0, 2, 3, 6, 7, 9},
  {0, 2, 3, 6, 8, 9},
  {0, 2, 3, 7, 8, 9},
  {0, 2, 4, 5, 6, 7},
  {0, 2, 4, 5, 6, 8},
  {0, 2, 4, 5, 6, 9},
  {0, 2, 4, 5, 7, 8},
  {0, 2, 4, 5, 7, 9},
  {0, 2, 4, 5, 8, 9},
  {0, 2, 4, 6, 7, 8},
  {0, 2, 4, 6, 7, 9},
  {0, 2, 4, 6, 8, 9},
  {0, 2, 4, 7, 8, 9},
  {0, 2, 5, 6, 7, 8},
  {0, 2, 5, 6, 7, 9},
  {0, 2, 5, 6, 8, 9},
  {0, 2, 5, 7, 8, 9},
  {0, 2, 6, 7, 8, 9},
  {0, 3, 4, 5, 6, 7},
  {0, 3, 4, 5, 6, 8},
  {0, 3, 4, 5, 6, 9},
  {0, 3, 4, 5, 7, 8},
  {0, 3, 4, 5, 7, 9},
  {0, 3, 4, 5, 8, 9},
  {0, 3, 4, 6, 7, 8},
  {0, 3, 4, 6, 7, 9},
  {0, 3, 4, 6, 8, 9},
  {0, 3, 4, 7, 8, 9},
  {0, 3, 5, 6, 7, 8},
  {0, 3, 5, 6, 7, 9},
  {0, 3, 5, 6, 8, 9},
  {0, 3, 5, 7, 8, 9},
  {0, 3, 6, 7, 8, 9},
  {0, 4, 5, 6, 7, 8},
  {0, 4, 5, 6, 7, 9},
  {0, 4, 5, 6, 8, 9},
  {0, 4, 5, 7, 8, 9},
  {0, 4, 6, 7, 8, 9},
  {0, 5, 6, 7, 8, 9},
  {1, 2, 3, 4, 5, 6},
  {1, 2, 3, 4, 5, 7},
  {1, 2, 3, 4, 5, 8},
  {1, 2, 3, 4, 5, 9},
  {1, 2, 3, 4, 6, 7},
  {1, 2, 3, 4, 6, 8},
  {1, 2, 3, 4, 6, 9},
  {1, 2, 3, 4, 7, 8},
  {1, 2, 3, 4, 7, 9},
  {1, 2, 3, 4, 8, 9},
  {1, 2, 3, 5, 6, 7},
  {1, 2, 3, 5, 6, 8},
  {1, 2, 3, 5, 6, 9},
  {1, 2, 3, 5, 7, 8},
  {1, 2, 3, 5, 7, 9},
  {1, 2, 3, 5, 8, 9},
  {1, 2, 3, 6, 7, 8},
  {1, 2, 3, 6, 7, 9},
  {1, 2, 3, 6, 8, 9},
  {1, 2, 3, 7, 8, 9},
  {1, 2, 4, 5, 6, 7},
  {1, 2, 4, 5, 6, 8},
  {1, 2, 4, 5, 6, 9},
  {1, 2, 4, 5, 7, 8},
  {1, 2, 4, 5, 7, 9},
  {1, 2, 4, 5, 8, 9},
  {1, 2, 4, 6, 7, 8},
  {1, 2, 4, 6, 7, 9},
  {1, 2, 4, 6, 8, 9},
  {1, 2, 4, 7, 8, 9},
  {1, 2, 5, 6, 7, 8},
  {1, 2, 5, 6, 7, 9},
  {1, 2, 5, 6, 8, 9},
  {1, 2, 5, 7, 8, 9},
  {1, 2, 6, 7, 8, 9},
  {1, 3, 4, 5, 6, 7},
  {1, 3, 4, 5, 6, 8},
  {1, 3, 4, 5, 6, 9},
  {1, 3, 4, 5, 7, 8},
  {1, 3, 4, 5, 7, 9},
  {1, 3, 4, 5, 8, 9},
  {1, 3, 4, 6, 7, 8},
  {1, 3, 4, 6, 7, 9},
  {1, 3, 4, 6, 8, 9},
  {1, 3, 4, 7, 8, 9},
  {1, 3, 5, 6, 7, 8},
  {1, 3, 5, 6, 7, 9},
  {1, 3, 5, 6, 8, 9},
  {1, 3, 5, 7, 8, 9},
  {1, 3, 6, 7, 8, 9},
  {1, 4, 5, 6, 7, 8},
  {1, 4, 5, 6, 7, 9},
  {1, 4, 5, 6, 8, 9},
  {1, 4, 5, 7, 8, 9},
  {1, 4, 6, 7, 8, 9},
  {1, 5, 6, 7, 8, 9},
  {2, 3, 4, 5, 6, 7},
  {2, 3, 4, 5, 6, 8},
  {2, 3, 4, 5, 6, 9},
  {2, 3, 4, 5, 7, 8},
  {2, 3, 4, 5, 7, 9},
  {2, 3, 4, 5, 8, 9},
  {2, 3, 4, 6, 7, 8},
  {2, 3, 4, 6, 7, 9},
  {2, 3, 4, 6, 8, 9},
  {2, 3, 4, 7, 8, 9},
  {2, 3, 5, 6, 7, 8},
  {2, 3, 5, 6, 7, 9},
  {2, 3, 5, 6, 8, 9},
  {2, 3, 5, 7, 8, 9},
  {2, 3, 6, 7, 8, 9},
  {2, 4, 5, 6, 7, 8},
  {2, 4, 5, 6, 7, 9},
  {2, 4, 5, 6, 8, 9},
  {2, 4, 5, 7, 8, 9},
  {2, 4, 6, 7, 8, 9},
  {2, 5, 6, 7, 8, 9},
  {3, 4, 5, 6, 7, 8},
  {3, 4, 5, 6, 7, 9},
  {3, 4, 5, 6, 8, 9},
  {3, 4, 5, 7, 8, 9},
  {3, 4, 6, 7, 8, 9},
  {3, 5, 6, 7, 8, 9},
  {4, 5, 6, 7, 8, 9}]
theorem fixedNimplyRow5_support_list_exact : fixedNimplyRow5Certificates.map TableSupportCertificate.support = fixedNimplyRow5SupportList := by rfl
theorem fixedNimplyRow5_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow5SupportList 6 = true := by decide
theorem fixedNimplyRow5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 6 →
      ∃ c ∈ fixedNimplyRow5Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow5Certificates fixedNimplyRow5SupportList 6 fixedNimplyRow5_support_list_exact fixedNimplyRow5_coverage_check
theorem fixedNimplyRow5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    7 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow5Zeros fixedNimplyRow5False
    fixedNimplyRow5Certificates 6 (by decide) fixedNimplyRow5_all_checked
    fixedNimplyRow5_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
