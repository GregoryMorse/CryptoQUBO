module
public import CryptoQUBO.TowerInverse0Dag
public import CryptoQUBO.TowerInverse0Witness
public import CryptoQUBO.AesLsbPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem tower_inverse0_source_zero_fips_output (z : Assignment 110)
    (hz : towerInverse0Qubo.eval z=0) :
    aesPhysicalOutput (aux:=94) z=
      aesLsbAssignment (aesReferenceInverseSbox (aesLsbByte (aesPhysicalInput (aux:=94) z))) := by
  let a := aesLsbByte (aesPhysicalInput (aux:=94) z)
  have hw := tower_inverse0_source_qubo_fips_witness a
  have hi : aesPhysicalInput (aux:=94) z=
      aesPhysicalInput (aux:=94) (towerInverse0Witness a) := by
    rw [hw.2.1]
    exact (aes_lsb_assignment_byte _).symm
  have he := tower_inverse0_source_zero_output_unique z (towerInverse0Witness a) hz hw.1 hi
  rw [hw.2.2] at he
  exact he

theorem tower_inverse0_source_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        towerInverse0Qubo.eval (joinAssignment (joinAssignment
          (aesLsbAssignment ab.1) (aesLsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceInverseSbox ab.1) :=
  aes_lsb_physical_qubo_encodes_bytes (aux:=94) towerInverse0Qubo aesReferenceInverseSbox
    tower_inverse0_source_global_nonnegative tower_inverse0_source_zero_fips_output
    towerInverse0Witness tower_inverse0_source_qubo_fips_witness

theorem tower_inverse0_source_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 94) =>
        towerInverse0Qubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesLsbByte xy.2=aesReferenceInverseSbox (aesLsbByte xy.1)) :=
  aes_lsb_physical_qubo_encodes_bits (aux:=94) towerInverse0Qubo aesReferenceInverseSbox
    tower_inverse0_source_qubo_encodes_bytes
end CryptoQUBO
