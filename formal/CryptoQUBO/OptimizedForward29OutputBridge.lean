module
public import CryptoQUBO.OptimizedForward29GraphBridge
public import CryptoQUBO.OptimizedForward29PhysicalOutputs
public import CryptoQUBO.OptimizedAesOutputBases
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedForward29GraphOutputResidualAffine (i : Fin 8) : Affine 217 :=
  xagDecodedSupportAffine optimizedForward29GraphPhysicalIndex
    (aes29OutputSupports i) ++ [.linear 1 ⟨8+i.val,by omega⟩]

theorem optimized_forward29_graph_output_residual_parity
    (i : Fin 8) (z : Assignment 217) :
    xagAffineParity (optimizedForward29GraphOutputResidualAffine i) z=
      Bool.xor (xagSupportParity (aes29OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z))
        (z ⟨8+i.val,by omega⟩) := by
  rw [optimizedForward29GraphOutputResidualAffine,xag_affine_parity_append,
    xag_decoded_support_affine_parity]
  have h : xagAffineParity ([.linear 1 ⟨8+i.val,by omega⟩] : Affine 217) z=
      z ⟨8+i.val,by omega⟩ := by
    simp only [xagAffineParity,affineEval_cons,affineEval_nil,linearTermEval,
      Int.one_mul,Int.add_zero]
    exact xag_integer_parity_bit _
  rw [h]

def optimizedForward29GraphOutputBasisAffine (i : Fin 8) : Affine 217 :=
  xagAffineSupportRows optimizedForward29GraphOutputResidualAffine
    (optimizedForward29OutputBasisSupports i)

def optimizedForward29GraphOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedForward29PhysicalSourceOutputAffineAt i)%2=
    xagAffineConstant (optimizedForward29GraphOutputBasisAffine i)%2 ∧
  (∀ j : Fin 217,
    xagAffineLinear (optimizedForward29PhysicalSourceOutputAffineAt i) j%2=
      xagAffineLinear (optimizedForward29GraphOutputBasisAffine i) j%2)

instance (i : Fin 8) :
    Decidable (optimizedForward29GraphOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_forward29_graph_output_coefficients :
    ∀ i : Fin 8, optimizedForward29GraphOutputCoefficientCertificate i := by
  decide +kernel

theorem optimized_forward29_source_output_graph_parity (i : Fin 8)
    (z : Assignment 217) :
    xagAffineParity (optimizedForward29PhysicalSourceOutputAffineAt i) z=
      xagSupportParity (optimizedForward29OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedForward29GraphOutputResidualAffine j) z) := by
  have hc := optimized_forward29_graph_output_coefficients i
  rw [← xag_affine_support_rows_parity]
  exact xag_affine_parity_coefficients _ _ hc.1 hc.2 z

theorem optimized_forward29_source_output_equations_graph (z : Assignment 217)
    (hrows : ∀ i : Fin 8,
      affineEval (optimizedForward29PhysicalSourceOutputAffineAt i) z=0) :
    ∀ i : Fin 8,
      xagSupportParity (aes29OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z)=
          z ⟨8+i.val,by omega⟩ := by
  have hb : ∀ i : Fin 8,
      xagSupportParity (optimizedForward29OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedForward29GraphOutputResidualAffine j) z)=false := by
    intro i
    rw [← optimized_forward29_source_output_graph_parity]
    exact xag_affine_zero_parity _ _ (hrows i)
  have hr := (optimized_forward29_output_basis_equivalent _).mp hb
  intro i
  have h := hr i
  rw [optimized_forward29_graph_output_residual_parity] at h
  cases hg : xagSupportParity (aes29OutputSupports i)
      (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z) <;>
    cases hy : z ⟨8+i.val,by omega⟩ <;> simp_all

end CryptoQUBO
