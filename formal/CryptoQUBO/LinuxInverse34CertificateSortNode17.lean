module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree18
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree25
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode17Split : xagSparseSplit optimizedInverse34CertificateNode17Input = (optimizedInverse34CertificateNode18Input, optimizedInverse34CertificateNode25Input) := by
  rfl
#check optimizedInverse34CertificateNode17Split

private theorem optimizedInverse34CertificateNode17Proof : xagSparseSortFuel 7277 optimizedInverse34CertificateNode17Input = optimizedInverse34CertificateNode17Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode17Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode18Proof, optimizedInverse34CertificateNode25Proof]
  decide +kernel
#check optimizedInverse34CertificateNode17Proof

#print axioms optimizedInverse34CertificateNode17Split
#print axioms optimizedInverse34CertificateNode17Proof

end CryptoQUBO
