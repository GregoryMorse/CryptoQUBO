module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode51Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode51Input = optimizedInverse34CertificateNode51Sorted := by
  rfl
#check optimizedInverse34CertificateNode51Proof

private theorem optimizedInverse34CertificateNode52Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode52Input = optimizedInverse34CertificateNode52Sorted := by
  rfl
#check optimizedInverse34CertificateNode52Proof

private theorem optimizedInverse34CertificateNode50Split : xagSparseSplit optimizedInverse34CertificateNode50Input = (optimizedInverse34CertificateNode51Input, optimizedInverse34CertificateNode52Input) := by
  rfl
#check optimizedInverse34CertificateNode50Split

private theorem optimizedInverse34CertificateNode50Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode50Input = optimizedInverse34CertificateNode50Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode50Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode51Proof, optimizedInverse34CertificateNode52Proof]
  rfl
#check optimizedInverse34CertificateNode50Proof

private theorem optimizedInverse34CertificateNode54Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode54Input = optimizedInverse34CertificateNode54Sorted := by
  rfl
#check optimizedInverse34CertificateNode54Proof

private theorem optimizedInverse34CertificateNode55Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode55Input = optimizedInverse34CertificateNode55Sorted := by
  rfl
#check optimizedInverse34CertificateNode55Proof

private theorem optimizedInverse34CertificateNode53Split : xagSparseSplit optimizedInverse34CertificateNode53Input = (optimizedInverse34CertificateNode54Input, optimizedInverse34CertificateNode55Input) := by
  rfl
#check optimizedInverse34CertificateNode53Split

private theorem optimizedInverse34CertificateNode53Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode53Input = optimizedInverse34CertificateNode53Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode53Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode54Proof, optimizedInverse34CertificateNode55Proof]
  rfl
#check optimizedInverse34CertificateNode53Proof

private theorem optimizedInverse34CertificateNode49Split : xagSparseSplit optimizedInverse34CertificateNode49Input = (optimizedInverse34CertificateNode50Input, optimizedInverse34CertificateNode53Input) := by
  rfl
#check optimizedInverse34CertificateNode49Split

private theorem optimizedInverse34CertificateNode49Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode49Input = optimizedInverse34CertificateNode49Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode49Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode50Proof, optimizedInverse34CertificateNode53Proof]
  rfl
#check optimizedInverse34CertificateNode49Proof

#print axioms optimizedInverse34CertificateNode51Proof
#print axioms optimizedInverse34CertificateNode52Proof
#print axioms optimizedInverse34CertificateNode50Split
#print axioms optimizedInverse34CertificateNode50Proof
#print axioms optimizedInverse34CertificateNode54Proof
#print axioms optimizedInverse34CertificateNode55Proof
#print axioms optimizedInverse34CertificateNode53Split
#print axioms optimizedInverse34CertificateNode53Proof
#print axioms optimizedInverse34CertificateNode49Split
#print axioms optimizedInverse34CertificateNode49Proof

end CryptoQUBO
