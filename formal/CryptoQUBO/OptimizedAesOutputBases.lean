module
public import CryptoQUBO.AesMsb
public import CryptoQUBO.XagSupport
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO
-- Exact selected output-basis masks from the pinned source instance observation.

def optimizedForward32OutputBasisSupports (i : Fin 8) : List (Fin 8) :=
  ([[0,1],[0,3],[3,4],[0,1,3],[0,2,5],[3,4,7],[1,2,4,6],[6,7]]).getD i.val []

set_option maxHeartbeats 10000000 in
theorem optimized_forward32_output_basis_bytes (a : AesByte) :
    (∀ i, xagSupportParity (optimizedForward32OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
      (∀ j, aesMsbAssignment a j=false) := by
  have h : ∀ a : AesByte,
      (∀ i, xagSupportParity (optimizedForward32OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
        (∀ j, aesMsbAssignment a j=false) := by decide
  exact h a

theorem optimized_forward32_output_basis_equivalent (rows : Assignment 8) :
    (∀ i, xagSupportParity (optimizedForward32OutputBasisSupports i) rows=false) ↔
      (∀ j, rows j=false) := by
  obtain ⟨a,ha⟩ := aes_msb_assignment_bijective.2 rows
  rw [← ha]
  exact optimized_forward32_output_basis_bytes a

def optimizedInverse34OutputBasisSupports (i : Fin 8) : List (Fin 8) :=
  ([[7],[0,3],[0,5],[0,6],[1,2,7],[0,2,3,5],[0,3,4,6],[0,1,2,7]]).getD i.val []

set_option maxHeartbeats 10000000 in
theorem optimized_inverse34_output_basis_bytes (a : AesByte) :
    (∀ i, xagSupportParity (optimizedInverse34OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
      (∀ j, aesMsbAssignment a j=false) := by
  have h : ∀ a : AesByte,
      (∀ i, xagSupportParity (optimizedInverse34OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
        (∀ j, aesMsbAssignment a j=false) := by decide
  exact h a

theorem optimized_inverse34_output_basis_equivalent (rows : Assignment 8) :
    (∀ i, xagSupportParity (optimizedInverse34OutputBasisSupports i) rows=false) ↔
      (∀ j, rows j=false) := by
  obtain ⟨a,ha⟩ := aes_msb_assignment_bijective.2 rows
  rw [← ha]
  exact optimized_inverse34_output_basis_bytes a

def optimizedForward29OutputBasisSupports (i : Fin 8) : List (Fin 8) :=
  ([[0,1,2,5],[0,2,3,4,7],[1,3],[0,4],[0,1],[5],[1,4,7],[0,4,6,7]]).getD i.val []

set_option maxHeartbeats 10000000 in
theorem optimized_forward29_output_basis_bytes (a : AesByte) :
    (∀ i, xagSupportParity (optimizedForward29OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
      (∀ j, aesMsbAssignment a j=false) := by
  have h : ∀ a : AesByte,
      (∀ i, xagSupportParity (optimizedForward29OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
        (∀ j, aesMsbAssignment a j=false) := by decide
  exact h a

theorem optimized_forward29_output_basis_equivalent (rows : Assignment 8) :
    (∀ i, xagSupportParity (optimizedForward29OutputBasisSupports i) rows=false) ↔
      (∀ j, rows j=false) := by
  obtain ⟨a,ha⟩ := aes_msb_assignment_bijective.2 rows
  rw [← ha]
  exact optimized_forward29_output_basis_bytes a

def optimizedRebased32OutputBasisSupports (i : Fin 8) : List (Fin 8) :=
  ([[0,1],[0,3],[3,4],[0,1,3],[0,2,5],[3,4,7],[1,2,4,6],[6,7]]).getD i.val []

set_option maxHeartbeats 10000000 in
theorem optimized_rebased32_output_basis_bytes (a : AesByte) :
    (∀ i, xagSupportParity (optimizedRebased32OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
      (∀ j, aesMsbAssignment a j=false) := by
  have h : ∀ a : AesByte,
      (∀ i, xagSupportParity (optimizedRebased32OutputBasisSupports i) (aesMsbAssignment a)=false) ↔
        (∀ j, aesMsbAssignment a j=false) := by decide
  exact h a

theorem optimized_rebased32_output_basis_equivalent (rows : Assignment 8) :
    (∀ i, xagSupportParity (optimizedRebased32OutputBasisSupports i) rows=false) ↔
      (∀ j, rows j=false) := by
  obtain ⟨a,ha⟩ := aes_msb_assignment_bijective.2 rows
  rw [← ha]
  exact optimized_rebased32_output_basis_bytes a

theorem optimized_rebased32_same_output_basis :
    optimizedRebased32OutputBasisSupports=optimizedForward32OutputBasisSupports := by
  rfl

end CryptoQUBO
