module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode27Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode27Input = optimizedInverse34CertificateNode27Sorted := by
  rfl
#check optimizedInverse34CertificateNode27Proof

private theorem optimizedInverse34CertificateNode28Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode28Input = optimizedInverse34CertificateNode28Sorted := by
  rfl
#check optimizedInverse34CertificateNode28Proof

private theorem optimizedInverse34CertificateNode26Split : xagSparseSplit optimizedInverse34CertificateNode26Input = (optimizedInverse34CertificateNode27Input, optimizedInverse34CertificateNode28Input) := by
  rfl
#check optimizedInverse34CertificateNode26Split

private theorem optimizedInverse34CertificateNode26Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode26Input = optimizedInverse34CertificateNode26Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode26Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode27Proof, optimizedInverse34CertificateNode28Proof]
  rfl
#check optimizedInverse34CertificateNode26Proof

private theorem optimizedInverse34CertificateNode30Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode30Input = optimizedInverse34CertificateNode30Sorted := by
  rfl
#check optimizedInverse34CertificateNode30Proof

private theorem optimizedInverse34CertificateNode31Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode31Input = optimizedInverse34CertificateNode31Sorted := by
  rfl
#check optimizedInverse34CertificateNode31Proof

private theorem optimizedInverse34CertificateNode29Split : xagSparseSplit optimizedInverse34CertificateNode29Input = (optimizedInverse34CertificateNode30Input, optimizedInverse34CertificateNode31Input) := by
  rfl
#check optimizedInverse34CertificateNode29Split

private theorem optimizedInverse34CertificateNode29Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode29Input = optimizedInverse34CertificateNode29Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode29Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode30Proof, optimizedInverse34CertificateNode31Proof]
  rfl
#check optimizedInverse34CertificateNode29Proof

private theorem optimizedInverse34CertificateNode25Split : xagSparseSplit optimizedInverse34CertificateNode25Input = (optimizedInverse34CertificateNode26Input, optimizedInverse34CertificateNode29Input) := by
  rfl
#check optimizedInverse34CertificateNode25Split

private theorem optimizedInverse34CertificateNode25Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode25Input = optimizedInverse34CertificateNode25Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode25Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode26Proof, optimizedInverse34CertificateNode29Proof]
  rfl
#check optimizedInverse34CertificateNode25Proof

#print axioms optimizedInverse34CertificateNode27Proof
#print axioms optimizedInverse34CertificateNode28Proof
#print axioms optimizedInverse34CertificateNode26Split
#print axioms optimizedInverse34CertificateNode26Proof
#print axioms optimizedInverse34CertificateNode30Proof
#print axioms optimizedInverse34CertificateNode31Proof
#print axioms optimizedInverse34CertificateNode29Split
#print axioms optimizedInverse34CertificateNode29Proof
#print axioms optimizedInverse34CertificateNode25Split
#print axioms optimizedInverse34CertificateNode25Proof

end CryptoQUBO
