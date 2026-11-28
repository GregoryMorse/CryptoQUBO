module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode12Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode12Input = optimizedInverse34CertificateNode12Sorted := by
  rfl
#check optimizedInverse34CertificateNode12Proof

private theorem optimizedInverse34CertificateNode13Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode13Input = optimizedInverse34CertificateNode13Sorted := by
  rfl
#check optimizedInverse34CertificateNode13Proof

private theorem optimizedInverse34CertificateNode11Split : xagSparseSplit optimizedInverse34CertificateNode11Input = (optimizedInverse34CertificateNode12Input, optimizedInverse34CertificateNode13Input) := by
  rfl
#check optimizedInverse34CertificateNode11Split

private theorem optimizedInverse34CertificateNode11Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode11Input = optimizedInverse34CertificateNode11Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode11Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode12Proof, optimizedInverse34CertificateNode13Proof]
  rfl
#check optimizedInverse34CertificateNode11Proof

private theorem optimizedInverse34CertificateNode15Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode15Input = optimizedInverse34CertificateNode15Sorted := by
  rfl
#check optimizedInverse34CertificateNode15Proof

private theorem optimizedInverse34CertificateNode16Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode16Input = optimizedInverse34CertificateNode16Sorted := by
  rfl
#check optimizedInverse34CertificateNode16Proof

private theorem optimizedInverse34CertificateNode14Split : xagSparseSplit optimizedInverse34CertificateNode14Input = (optimizedInverse34CertificateNode15Input, optimizedInverse34CertificateNode16Input) := by
  rfl
#check optimizedInverse34CertificateNode14Split

private theorem optimizedInverse34CertificateNode14Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode14Input = optimizedInverse34CertificateNode14Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode14Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode15Proof, optimizedInverse34CertificateNode16Proof]
  rfl
#check optimizedInverse34CertificateNode14Proof

private theorem optimizedInverse34CertificateNode10Split : xagSparseSplit optimizedInverse34CertificateNode10Input = (optimizedInverse34CertificateNode11Input, optimizedInverse34CertificateNode14Input) := by
  rfl
#check optimizedInverse34CertificateNode10Split

private theorem optimizedInverse34CertificateNode10Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode10Input = optimizedInverse34CertificateNode10Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode10Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode11Proof, optimizedInverse34CertificateNode14Proof]
  rfl
#check optimizedInverse34CertificateNode10Proof

#print axioms optimizedInverse34CertificateNode12Proof
#print axioms optimizedInverse34CertificateNode13Proof
#print axioms optimizedInverse34CertificateNode11Split
#print axioms optimizedInverse34CertificateNode11Proof
#print axioms optimizedInverse34CertificateNode15Proof
#print axioms optimizedInverse34CertificateNode16Proof
#print axioms optimizedInverse34CertificateNode14Split
#print axioms optimizedInverse34CertificateNode14Proof
#print axioms optimizedInverse34CertificateNode10Split
#print axioms optimizedInverse34CertificateNode10Proof

end CryptoQUBO
