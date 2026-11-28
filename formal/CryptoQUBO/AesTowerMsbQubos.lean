module
public import CryptoQUBO.AesLsbToMsbQubo
public import CryptoQUBO.TowerForward0Encoding
public import CryptoQUBO.TowerForward4Encoding
public import CryptoQUBO.TowerInverse0Encoding
public import CryptoQUBO.TowerInverse4Encoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerForward0MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerForward0Qubo

theorem tower_forward0_msb_qubo_global_nonnegative (z : Assignment 110) :
    0≤towerForward0MsbQubo.eval z :=
  aes_lsb_to_msb_qubo_global_nonnegative (a:=94) towerForward0Qubo
    tower_forward0_source_global_nonnegative z

theorem tower_forward0_msb_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        towerForward0MsbQubo.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1) :=
  aes_lsb_to_msb_qubo_encodes_bytes (a:=94) towerForward0Qubo aesReferenceSbox
    tower_forward0_source_qubo_encodes_bytes

theorem tower_forward0_msb_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 94) =>
        towerForward0MsbQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceSbox (aesMsbByte xy.1)) :=
  aes_physical_qubo_encodes_bits (aux:=94) towerForward0MsbQubo aesReferenceSbox
    tower_forward0_msb_qubo_encodes_bytes

def towerForward4MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerForward4Qubo

theorem tower_forward4_msb_qubo_global_nonnegative (z : Assignment 110) :
    0≤towerForward4MsbQubo.eval z :=
  aes_lsb_to_msb_qubo_global_nonnegative (a:=94) towerForward4Qubo
    tower_forward4_source_global_nonnegative z

theorem tower_forward4_msb_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        towerForward4MsbQubo.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1) :=
  aes_lsb_to_msb_qubo_encodes_bytes (a:=94) towerForward4Qubo aesReferenceSbox
    tower_forward4_source_qubo_encodes_bytes

theorem tower_forward4_msb_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 94) =>
        towerForward4MsbQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceSbox (aesMsbByte xy.1)) :=
  aes_physical_qubo_encodes_bits (aux:=94) towerForward4MsbQubo aesReferenceSbox
    tower_forward4_msb_qubo_encodes_bytes

def towerInverse0MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerInverse0Qubo

theorem tower_inverse0_msb_qubo_global_nonnegative (z : Assignment 110) :
    0≤towerInverse0MsbQubo.eval z :=
  aes_lsb_to_msb_qubo_global_nonnegative (a:=94) towerInverse0Qubo
    tower_inverse0_source_global_nonnegative z

theorem tower_inverse0_msb_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        towerInverse0MsbQubo.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceInverseSbox ab.1) :=
  aes_lsb_to_msb_qubo_encodes_bytes (a:=94) towerInverse0Qubo aesReferenceInverseSbox
    tower_inverse0_source_qubo_encodes_bytes

theorem tower_inverse0_msb_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 94) =>
        towerInverse0MsbQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceInverseSbox (aesMsbByte xy.1)) :=
  aes_physical_qubo_encodes_bits (aux:=94) towerInverse0MsbQubo aesReferenceInverseSbox
    tower_inverse0_msb_qubo_encodes_bytes

def towerInverse4MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerInverse4Qubo

theorem tower_inverse4_msb_qubo_global_nonnegative (z : Assignment 110) :
    0≤towerInverse4MsbQubo.eval z :=
  aes_lsb_to_msb_qubo_global_nonnegative (a:=94) towerInverse4Qubo
    tower_inverse4_source_global_nonnegative z

theorem tower_inverse4_msb_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        towerInverse4MsbQubo.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceInverseSbox ab.1) :=
  aes_lsb_to_msb_qubo_encodes_bytes (a:=94) towerInverse4Qubo aesReferenceInverseSbox
    tower_inverse4_source_qubo_encodes_bytes

theorem tower_inverse4_msb_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 94) =>
        towerInverse4MsbQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceInverseSbox (aesMsbByte xy.1)) :=
  aes_physical_qubo_encodes_bits (aux:=94) towerInverse4MsbQubo aesReferenceInverseSbox
    tower_inverse4_msb_qubo_encodes_bytes

end CryptoQUBO
