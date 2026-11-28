module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode20Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode20Input = optimizedInverse34CertificateNode20Sorted := by
  rfl
#check optimizedInverse34CertificateNode20Proof

private theorem optimizedInverse34CertificateNode21Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode21Input = optimizedInverse34CertificateNode21Sorted := by
  rfl
#check optimizedInverse34CertificateNode21Proof

private theorem optimizedInverse34CertificateNode19Split : xagSparseSplit optimizedInverse34CertificateNode19Input = (optimizedInverse34CertificateNode20Input, optimizedInverse34CertificateNode21Input) := by
  rfl
#check optimizedInverse34CertificateNode19Split

private theorem optimizedInverse34CertificateNode19Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode19Input = optimizedInverse34CertificateNode19Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode19Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode20Proof, optimizedInverse34CertificateNode21Proof]
  rfl
#check optimizedInverse34CertificateNode19Proof

private theorem optimizedInverse34CertificateNode23Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode23Input = optimizedInverse34CertificateNode23Sorted := by
  rfl
#check optimizedInverse34CertificateNode23Proof

private theorem optimizedInverse34CertificateNode24Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode24Input = optimizedInverse34CertificateNode24Sorted := by
  rfl
#check optimizedInverse34CertificateNode24Proof

private theorem optimizedInverse34CertificateNode22Split : xagSparseSplit optimizedInverse34CertificateNode22Input = (optimizedInverse34CertificateNode23Input, optimizedInverse34CertificateNode24Input) := by
  rfl
#check optimizedInverse34CertificateNode22Split

private theorem optimizedInverse34CertificateNode22Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode22Input = optimizedInverse34CertificateNode22Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode22Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode23Proof, optimizedInverse34CertificateNode24Proof]
  rfl
#check optimizedInverse34CertificateNode22Proof

private theorem optimizedInverse34CertificateNode18Split : xagSparseSplit optimizedInverse34CertificateNode18Input = (optimizedInverse34CertificateNode19Input, optimizedInverse34CertificateNode22Input) := by
  rfl
#check optimizedInverse34CertificateNode18Split

private theorem optimizedInverse34CertificateNode18Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode18Input = optimizedInverse34CertificateNode18Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode18Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode19Proof, optimizedInverse34CertificateNode22Proof]
  rfl
#check optimizedInverse34CertificateNode18Proof

#print axioms optimizedInverse34CertificateNode20Proof
#print axioms optimizedInverse34CertificateNode21Proof
#print axioms optimizedInverse34CertificateNode19Split
#print axioms optimizedInverse34CertificateNode19Proof
#print axioms optimizedInverse34CertificateNode23Proof
#print axioms optimizedInverse34CertificateNode24Proof
#print axioms optimizedInverse34CertificateNode22Split
#print axioms optimizedInverse34CertificateNode22Proof
#print axioms optimizedInverse34CertificateNode18Split
#print axioms optimizedInverse34CertificateNode18Proof

end CryptoQUBO
