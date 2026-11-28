module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortNode33
import all CryptoQUBO.LinuxInverse34CertificateSortNode48
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode32Split : xagSparseSplit optimizedInverse34CertificateNode32Input = (optimizedInverse34CertificateNode33Input, optimizedInverse34CertificateNode48Input) := by
  decide +kernel
#check optimizedInverse34CertificateNode32Split

private theorem optimizedInverse34CertificateNode32Proof : xagSparseSortFuel 7278 optimizedInverse34CertificateNode32Input = optimizedInverse34CertificateNode32Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode32Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode33Proof, optimizedInverse34CertificateNode48Proof]
  decide +kernel
#check optimizedInverse34CertificateNode32Proof

#print axioms optimizedInverse34CertificateNode32Split
#print axioms optimizedInverse34CertificateNode32Proof

end CryptoQUBO
