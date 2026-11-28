module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree34
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree41
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode33Split : xagSparseSplit optimizedInverse34CertificateNode33Input = (optimizedInverse34CertificateNode34Input, optimizedInverse34CertificateNode41Input) := by
  rfl
#check optimizedInverse34CertificateNode33Split

private theorem optimizedInverse34CertificateNode33Proof : xagSparseSortFuel 7277 optimizedInverse34CertificateNode33Input = optimizedInverse34CertificateNode33Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode33Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode34Proof, optimizedInverse34CertificateNode41Proof]
  decide +kernel
#check optimizedInverse34CertificateNode33Proof

#print axioms optimizedInverse34CertificateNode33Split
#print axioms optimizedInverse34CertificateNode33Proof

end CryptoQUBO
