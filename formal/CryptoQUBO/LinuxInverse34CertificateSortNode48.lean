module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree49
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree56
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode48Split : xagSparseSplit optimizedInverse34CertificateNode48Input = (optimizedInverse34CertificateNode49Input, optimizedInverse34CertificateNode56Input) := by
  rfl
#check optimizedInverse34CertificateNode48Split

private theorem optimizedInverse34CertificateNode48Proof : xagSparseSortFuel 7277 optimizedInverse34CertificateNode48Input = optimizedInverse34CertificateNode48Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode48Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode49Proof, optimizedInverse34CertificateNode56Proof]
  decide +kernel
#check optimizedInverse34CertificateNode48Proof

#print axioms optimizedInverse34CertificateNode48Split
#print axioms optimizedInverse34CertificateNode48Proof

end CryptoQUBO
