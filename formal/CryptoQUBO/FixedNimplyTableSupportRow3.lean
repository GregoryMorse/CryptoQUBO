module
public import CryptoQUBO.FixedNimplyTableSupportRow2
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow3Zeros : Finset (Fin 16) := {0, 2, 6, 9, 11, 12, 14}
def fixedNimplyRow3False : Finset (Fin 16) := {4, 5}
def fixedNimplyRow3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩]
theorem fixedNimplyRow3Chunk0_check :
    fixedNimplyRow3Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False) = true := by decide
theorem fixedNimplyRow3Chunk0_checked : ∀ c ∈ fixedNimplyRow3Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False fixedNimplyRow3Chunk0 fixedNimplyRow3Chunk0_check

def fixedNimplyRow3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 4), (1, 7)], [(1, 0), (-1, 2), (2, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 4), (1, 7), (1, 8)], [(2, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem fixedNimplyRow3Chunk1_check :
    fixedNimplyRow3Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False) = true := by decide
theorem fixedNimplyRow3Chunk1_checked : ∀ c ∈ fixedNimplyRow3Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False fixedNimplyRow3Chunk1 fixedNimplyRow3Chunk1_check

def fixedNimplyRow3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 7)], [(2, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 3), (1, 4)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩]
theorem fixedNimplyRow3Chunk2_check :
    fixedNimplyRow3Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False) = true := by decide
theorem fixedNimplyRow3Chunk2_checked : ∀ c ∈ fixedNimplyRow3Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False fixedNimplyRow3Chunk2 fixedNimplyRow3Chunk2_check

def fixedNimplyRow3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 4), (1, 7)], [(-1, 2), (2, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩]
theorem fixedNimplyRow3Chunk3_check :
    fixedNimplyRow3Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False) = true := by decide
theorem fixedNimplyRow3Chunk3_checked : ∀ c ∈ fixedNimplyRow3Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False fixedNimplyRow3Chunk3 fixedNimplyRow3Chunk3_check

def fixedNimplyRow3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 4), (1, 7)], [(1, 0), (-1, 2), (2, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 4)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 15)], [(-1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem fixedNimplyRow3Chunk4_check :
    fixedNimplyRow3Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False) = true := by decide
theorem fixedNimplyRow3Chunk4_checked : ∀ c ∈ fixedNimplyRow3Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False fixedNimplyRow3Chunk4 fixedNimplyRow3Chunk4_check

def fixedNimplyRow3Certificates : List TableSupportCertificate := fixedNimplyRow3Chunk0 ++ (fixedNimplyRow3Chunk1 ++ (fixedNimplyRow3Chunk2 ++ (fixedNimplyRow3Chunk3 ++ (fixedNimplyRow3Chunk4))))
theorem fixedNimplyRow3_all_checked : ∀ c ∈ fixedNimplyRow3Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False := by
  intro c hc
  simp only [fixedNimplyRow3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact fixedNimplyRow3Chunk0_checked c h0
  · exact fixedNimplyRow3Chunk1_checked c h1
  · exact fixedNimplyRow3Chunk2_checked c h2
  · exact fixedNimplyRow3Chunk3_checked c h3
  · exact fixedNimplyRow3Chunk4_checked c h4
def fixedNimplyRow3SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3, 4, 5, 6},
  {0, 1, 2, 3, 4, 5, 7},
  {0, 1, 2, 3, 4, 5, 8},
  {0, 1, 2, 3, 4, 5, 9},
  {0, 1, 2, 3, 4, 6, 7},
  {0, 1, 2, 3, 4, 6, 8},
  {0, 1, 2, 3, 4, 6, 9},
  {0, 1, 2, 3, 4, 7, 8},
  {0, 1, 2, 3, 4, 7, 9},
  {0, 1, 2, 3, 4, 8, 9},
  {0, 1, 2, 3, 5, 6, 7},
  {0, 1, 2, 3, 5, 6, 8},
  {0, 1, 2, 3, 5, 6, 9},
  {0, 1, 2, 3, 5, 7, 8},
  {0, 1, 2, 3, 5, 7, 9},
  {0, 1, 2, 3, 5, 8, 9},
  {0, 1, 2, 3, 6, 7, 8},
  {0, 1, 2, 3, 6, 7, 9},
  {0, 1, 2, 3, 6, 8, 9},
  {0, 1, 2, 3, 7, 8, 9},
  {0, 1, 2, 4, 5, 6, 7},
  {0, 1, 2, 4, 5, 6, 8},
  {0, 1, 2, 4, 5, 6, 9},
  {0, 1, 2, 4, 5, 7, 8},
  {0, 1, 2, 4, 5, 7, 9},
  {0, 1, 2, 4, 5, 8, 9},
  {0, 1, 2, 4, 6, 7, 8},
  {0, 1, 2, 4, 6, 7, 9},
  {0, 1, 2, 4, 6, 8, 9},
  {0, 1, 2, 4, 7, 8, 9},
  {0, 1, 2, 5, 6, 7, 8},
  {0, 1, 2, 5, 6, 7, 9},
  {0, 1, 2, 5, 6, 8, 9},
  {0, 1, 2, 5, 7, 8, 9},
  {0, 1, 2, 6, 7, 8, 9},
  {0, 1, 3, 4, 5, 6, 7},
  {0, 1, 3, 4, 5, 6, 8},
  {0, 1, 3, 4, 5, 6, 9},
  {0, 1, 3, 4, 5, 7, 8},
  {0, 1, 3, 4, 5, 7, 9},
  {0, 1, 3, 4, 5, 8, 9},
  {0, 1, 3, 4, 6, 7, 8},
  {0, 1, 3, 4, 6, 7, 9},
  {0, 1, 3, 4, 6, 8, 9},
  {0, 1, 3, 4, 7, 8, 9},
  {0, 1, 3, 5, 6, 7, 8},
  {0, 1, 3, 5, 6, 7, 9},
  {0, 1, 3, 5, 6, 8, 9},
  {0, 1, 3, 5, 7, 8, 9},
  {0, 1, 3, 6, 7, 8, 9},
  {0, 1, 4, 5, 6, 7, 8},
  {0, 1, 4, 5, 6, 7, 9},
  {0, 1, 4, 5, 6, 8, 9},
  {0, 1, 4, 5, 7, 8, 9},
  {0, 1, 4, 6, 7, 8, 9},
  {0, 1, 5, 6, 7, 8, 9},
  {0, 2, 3, 4, 5, 6, 7},
  {0, 2, 3, 4, 5, 6, 8},
  {0, 2, 3, 4, 5, 6, 9},
  {0, 2, 3, 4, 5, 7, 8},
  {0, 2, 3, 4, 5, 7, 9},
  {0, 2, 3, 4, 5, 8, 9},
  {0, 2, 3, 4, 6, 7, 8},
  {0, 2, 3, 4, 6, 7, 9},
  {0, 2, 3, 4, 6, 8, 9},
  {0, 2, 3, 4, 7, 8, 9},
  {0, 2, 3, 5, 6, 7, 8},
  {0, 2, 3, 5, 6, 7, 9},
  {0, 2, 3, 5, 6, 8, 9},
  {0, 2, 3, 5, 7, 8, 9},
  {0, 2, 3, 6, 7, 8, 9},
  {0, 2, 4, 5, 6, 7, 8},
  {0, 2, 4, 5, 6, 7, 9},
  {0, 2, 4, 5, 6, 8, 9},
  {0, 2, 4, 5, 7, 8, 9},
  {0, 2, 4, 6, 7, 8, 9},
  {0, 2, 5, 6, 7, 8, 9},
  {0, 3, 4, 5, 6, 7, 8},
  {0, 3, 4, 5, 6, 7, 9},
  {0, 3, 4, 5, 6, 8, 9},
  {0, 3, 4, 5, 7, 8, 9},
  {0, 3, 4, 6, 7, 8, 9},
  {0, 3, 5, 6, 7, 8, 9},
  {0, 4, 5, 6, 7, 8, 9},
  {1, 2, 3, 4, 5, 6, 7},
  {1, 2, 3, 4, 5, 6, 8},
  {1, 2, 3, 4, 5, 6, 9},
  {1, 2, 3, 4, 5, 7, 8},
  {1, 2, 3, 4, 5, 7, 9},
  {1, 2, 3, 4, 5, 8, 9},
  {1, 2, 3, 4, 6, 7, 8},
  {1, 2, 3, 4, 6, 7, 9},
  {1, 2, 3, 4, 6, 8, 9},
  {1, 2, 3, 4, 7, 8, 9},
  {1, 2, 3, 5, 6, 7, 8},
  {1, 2, 3, 5, 6, 7, 9},
  {1, 2, 3, 5, 6, 8, 9},
  {1, 2, 3, 5, 7, 8, 9},
  {1, 2, 3, 6, 7, 8, 9},
  {1, 2, 4, 5, 6, 7, 8},
  {1, 2, 4, 5, 6, 7, 9},
  {1, 2, 4, 5, 6, 8, 9},
  {1, 2, 4, 5, 7, 8, 9},
  {1, 2, 4, 6, 7, 8, 9},
  {1, 2, 5, 6, 7, 8, 9},
  {1, 3, 4, 5, 6, 7, 8},
  {1, 3, 4, 5, 6, 7, 9},
  {1, 3, 4, 5, 6, 8, 9},
  {1, 3, 4, 5, 7, 8, 9},
  {1, 3, 4, 6, 7, 8, 9},
  {1, 3, 5, 6, 7, 8, 9},
  {1, 4, 5, 6, 7, 8, 9},
  {2, 3, 4, 5, 6, 7, 8},
  {2, 3, 4, 5, 6, 7, 9},
  {2, 3, 4, 5, 6, 8, 9},
  {2, 3, 4, 5, 7, 8, 9},
  {2, 3, 4, 6, 7, 8, 9},
  {2, 3, 5, 6, 7, 8, 9},
  {2, 4, 5, 6, 7, 8, 9},
  {3, 4, 5, 6, 7, 8, 9}]
theorem fixedNimplyRow3_support_list_exact : fixedNimplyRow3Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem fixedNimplyRow3_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow3SupportList 7 = true := by decide
theorem fixedNimplyRow3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 →
      ∃ c ∈ fixedNimplyRow3Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow3Certificates fixedNimplyRow3SupportList 7 fixedNimplyRow3_support_list_exact fixedNimplyRow3_coverage_check
theorem fixedNimplyRow3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow3Zeros fixedNimplyRow3False
    fixedNimplyRow3Certificates 7 (by decide) fixedNimplyRow3_all_checked
    fixedNimplyRow3_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
