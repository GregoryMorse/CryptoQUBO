module
public import CryptoQUBO.OptimizedForward32GraphBridge
public import CryptoQUBO.OptimizedForward32PhysicalOutputs
public import CryptoQUBO.OptimizedAesOutputBases
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedForward32GraphOutputResidualAffine (i : Fin 8) : Affine 141 :=
  xagDecodedSupportAffine optimizedForward32GraphPhysicalIndex
    (aesNist32OutputSupports i) ++ [.linear 1 ⟨8+i.val,by omega⟩]

theorem optimized_forward32_graph_output_residual_parity
    (i : Fin 8) (z : Assignment 141) :
    xagAffineParity (optimizedForward32GraphOutputResidualAffine i) z=
      Bool.xor (xagSupportParity (aesNist32OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z))
        (z ⟨8+i.val,by omega⟩) := by
  rw [optimizedForward32GraphOutputResidualAffine,xag_affine_parity_append,
    xag_decoded_support_affine_parity]
  have h : xagAffineParity ([.linear 1 ⟨8+i.val,by omega⟩] : Affine 141) z=
      z ⟨8+i.val,by omega⟩ := by
    simp only [xagAffineParity,affineEval_cons,affineEval_nil,linearTermEval,
      Int.one_mul,Int.add_zero]
    exact xag_integer_parity_bit _
  rw [h]

def optimizedForward32GraphOutputBasisAffine (i : Fin 8) : Affine 141 :=
  xagAffineSupportRows optimizedForward32GraphOutputResidualAffine
    (optimizedForward32OutputBasisSupports i)

def optimizedForward32GraphOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedForward32PhysicalSourceOutputAffineAt i)%2=
    xagAffineConstant (optimizedForward32GraphOutputBasisAffine i)%2 ∧
  (∀ j : Fin 141,
    xagAffineLinear (optimizedForward32PhysicalSourceOutputAffineAt i) j%2=
      xagAffineLinear (optimizedForward32GraphOutputBasisAffine i) j%2)

instance (i : Fin 8) :
    Decidable (optimizedForward32GraphOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_forward32_graph_output_coefficients :
    ∀ i : Fin 8, optimizedForward32GraphOutputCoefficientCertificate i := by
  decide +kernel

theorem optimized_forward32_source_output_graph_parity (i : Fin 8)
    (z : Assignment 141) :
    xagAffineParity (optimizedForward32PhysicalSourceOutputAffineAt i) z=
      xagSupportParity (optimizedForward32OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedForward32GraphOutputResidualAffine j) z) := by
  have hc := optimized_forward32_graph_output_coefficients i
  rw [← xag_affine_support_rows_parity]
  exact xag_affine_parity_coefficients _ _ hc.1 hc.2 z

theorem optimized_forward32_source_output_equations_graph (z : Assignment 141)
    (hrows : ∀ i : Fin 8,
      affineEval (optimizedForward32PhysicalSourceOutputAffineAt i) z=0) :
    ∀ i : Fin 8,
      xagSupportParity (aesNist32OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z)=
          z ⟨8+i.val,by omega⟩ := by
  have hb : ∀ i : Fin 8,
      xagSupportParity (optimizedForward32OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedForward32GraphOutputResidualAffine j) z)=false := by
    intro i
    rw [← optimized_forward32_source_output_graph_parity]
    exact xag_affine_zero_parity _ _ (hrows i)
  have hr := (optimized_forward32_output_basis_equivalent _).mp hb
  intro i
  have h := hr i
  rw [optimized_forward32_graph_output_residual_parity] at h
  cases hg : xagSupportParity (aesNist32OutputSupports i)
      (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z) <;>
    cases hy : z ⟨8+i.val,by omega⟩ <;> simp_all

end CryptoQUBO
