module
public import CryptoQUBO.TowerSource
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The mixed, low and high GF4 outputs of the literal three-atom mul4. -/
def AesCoreMulWires : Type := GF4 × GF4 × GF4

/-- Output coordinates, with the scaled mixed product expanded by gf4Scale. -/
def aesCoreMulOutput (w : AesCoreMulWires) : GF16 :=
  (gf4Add w.2.1 (gf4Scale w.1), gf4Add w.2.2 (gf4Scale w.1))

/-- Three copies of the checked-in GF4 polynomial, not a new multiplication gadget. -/
def aesCoreMulEnergy (a b : GF16) (w s : AesCoreMulWires) : Int :=
  publishedGF4Energy ⟨gf4Add a.2 a.1, gf4Add b.2 b.1, w.1⟩ s.1 +
  publishedGF4Energy ⟨a.1, b.1, w.2.1⟩ s.2.1 +
  publishedGF4Energy ⟨a.2, b.2, w.2.2⟩ s.2.2

def aesCoreMulCanonical (a b : GF16) : AesCoreMulWires :=
  (gf4Mul (gf4Add a.2 a.1) (gf4Add b.2 b.1),
   gf4Mul a.1 b.1, gf4Mul a.2 b.2)

def aesCoreMulWitness (a b : GF16) (w : AesCoreMulWires) : AesCoreMulWires :=
  (currentGF4Witness ⟨gf4Add a.2 a.1, gf4Add b.2 b.1, w.1⟩,
   currentGF4Witness ⟨a.1, b.1, w.2.1⟩,
   currentGF4Witness ⟨a.2, b.2, w.2.2⟩)

theorem aes_core_mul_output_coordinates (w : AesCoreMulWires) :
    aesCoreMulOutput w =
      ((Bool.xor w.2.1.1 (Bool.xor w.1.2 w.1.1), Bool.xor w.2.1.2 w.1.1),
       (Bool.xor w.2.2.1 (Bool.xor w.1.2 w.1.1), Bool.xor w.2.2.2 w.1.1)) := rfl

theorem aes_core_mul_canonical_output (a b : GF16) :
    aesCoreMulOutput (aesCoreMulCanonical a b) = gf16Mul a b := by
  simp only [aesCoreMulOutput, aesCoreMulCanonical, gf16Mul]
  rw [gf4_add_comm a.2 a.1, gf4_add_comm b.2 b.1]

theorem aes_core_mul_nonnegative (a b : GF16) (w s : AesCoreMulWires) :
    0 ≤ aesCoreMulEnergy a b w s := by
  have h0 := publishedGF4_nonnegative
    (GF4MulInput.mk (gf4Add a.2 a.1) (gf4Add b.2 b.1) w.1) s.1
  have h1 := publishedGF4_nonnegative (GF4MulInput.mk a.1 b.1 w.2.1) s.2.1
  have h2 := publishedGF4_nonnegative (GF4MulInput.mk a.2 b.2 w.2.2) s.2.2
  unfold aesCoreMulEnergy
  omega

theorem aes_core_mul_zero_sound (a b : GF16) (w s : AesCoreMulWires)
    (h : aesCoreMulEnergy a b w s = 0) : w = aesCoreMulCanonical a b := by
  have h0 := publishedGF4_nonnegative
    (GF4MulInput.mk (gf4Add a.2 a.1) (gf4Add b.2 b.1) w.1) s.1
  have h1 := publishedGF4_nonnegative (GF4MulInput.mk a.1 b.1 w.2.1) s.2.1
  have h2 := publishedGF4_nonnegative (GF4MulInput.mk a.2 b.2 w.2.2) s.2.2
  unfold aesCoreMulEnergy at h
  have e0 := publishedGF4_zero_sound _ _ (show
      publishedGF4Energy ⟨gf4Add a.2 a.1,gf4Add b.2 b.1,w.1⟩ s.1 = 0 by omega)
  have e1 := publishedGF4_zero_sound _ _ (show
      publishedGF4Energy ⟨a.1,b.1,w.2.1⟩ s.2.1 = 0 by omega)
  have e2 := publishedGF4_zero_sound _ _ (show
      publishedGF4Energy ⟨a.2,b.2,w.2.2⟩ s.2.2 = 0 by omega)
  exact Prod.ext e0 (Prod.ext e1 e2)

theorem aes_core_mul_witness_complete (a b : GF16) :
    aesCoreMulEnergy a b (aesCoreMulCanonical a b)
      (aesCoreMulWitness a b (aesCoreMulCanonical a b)) = 0 := by
  unfold aesCoreMulEnergy aesCoreMulWitness aesCoreMulCanonical
  rw [publishedGF4_witness_complete _ rfl, publishedGF4_witness_complete _ rfl,
    publishedGF4_witness_complete _ rfl]
  rfl

/-- 22 atomic output bits: three six-bit mul4 records and four inv4 outputs. -/
def AesCoreAtomicWires : Type := AesCoreMulWires × GF16 × AesCoreMulWires × AesCoreMulWires
/-- 19 gadget witness bits: three six-bit mul4 records and one inv4 witness. -/
def AesCoreAtomicWitness : Type := AesCoreMulWires × Bool × AesCoreMulWires × AesCoreMulWires

/-- The actual four flattened XOR supports feeding inv4, before quotient materialization. -/
def aesCoreSquareScaled (d : GF16) : GF16 :=
  ((d.1.1, Bool.xor d.1.1 d.1.2),
   (Bool.xor d.2.2 d.1.2, Bool.xor d.2.1 d.1.1))

def aesCoreInverseInput (a : GF256) (w : AesCoreMulWires) : GF16 :=
  gf16Add (aesCoreSquareScaled (gf16Add a.2 a.1)) (aesCoreMulOutput w)

/-- Nine GF4 atoms and exactly the current one-witness GF16 inversion atom.
    This is the atom subsystem on correct Boolean XOR values, not the total
    flattened 63-auxiliary QUBO (whose range/quotient bridge is separate). -/
def aesCoreAtomicEnergy (a : GF256) (w : AesCoreAtomicWires)
    (s : AesCoreAtomicWitness) : Int :=
  aesCoreMulEnergy a.2 a.1 w.1 s.1 +
  currentGF16Energy ⟨aesCoreInverseInput a w.1, w.2.1⟩ s.2.1 +
  aesCoreMulEnergy w.2.1 a.2 w.2.2.1 s.2.2.1 +
  aesCoreMulEnergy w.2.1 a.1 w.2.2.2 s.2.2.2

def aesCoreAtomicOutput (w : AesCoreAtomicWires) : GF256 :=
  (aesCoreMulOutput w.2.2.1, aesCoreMulOutput w.2.2.2)

def aesCoreAtomicCanonical (a : GF256) : AesCoreAtomicWires :=
  let p := aesCoreMulCanonical a.2 a.1
  let i := gf16Inv (aesCoreInverseInput a p)
  (p, i, aesCoreMulCanonical i a.2, aesCoreMulCanonical i a.1)

def aesCoreAtomicWitness (a : GF256) (w : AesCoreAtomicWires) : AesCoreAtomicWitness :=
  (aesCoreMulWitness a.2 a.1 w.1,
   currentGF16Witness ⟨aesCoreInverseInput a w.1, w.2.1⟩,
   aesCoreMulWitness w.2.1 a.2 w.2.2.1,
   aesCoreMulWitness w.2.1 a.1 w.2.2.2)

theorem aes_core_square_scaled (d : GF16) :
    aesCoreSquareScaled d = towerCodeSquareScaleGF16 d := rfl

theorem aes_core_inverse_input (a : GF256) :
    aesCoreInverseInput a (aesCoreMulCanonical a.2 a.1) =
      gf16Add (towerCodeSquareScaleGF16 (gf16Add a.2 a.1)) (gf16Mul a.2 a.1) := by
  rw [aesCoreInverseInput, aes_core_square_scaled, aes_core_mul_canonical_output]

theorem aes_core_atomic_nonnegative (a : GF256) (w : AesCoreAtomicWires)
    (s : AesCoreAtomicWitness) : 0 ≤ aesCoreAtomicEnergy a w s := by
  have h0 := aes_core_mul_nonnegative a.2 a.1 w.1 s.1
  have h1 := currentGF16_nonnegative
    (GF16InvInput.mk (aesCoreInverseInput a w.1) w.2.1) s.2.1
  have h2 := aes_core_mul_nonnegative w.2.1 a.2 w.2.2.1 s.2.2.1
  have h3 := aes_core_mul_nonnegative w.2.1 a.1 w.2.2.2 s.2.2.2
  unfold aesCoreAtomicEnergy
  omega

theorem aes_core_atomic_zero_sound (a : GF256) (w : AesCoreAtomicWires)
    (s : AesCoreAtomicWitness) (h : aesCoreAtomicEnergy a w s = 0) :
    w = aesCoreAtomicCanonical a := by
  have h0 := aes_core_mul_nonnegative a.2 a.1 w.1 s.1
  have h1 := currentGF16_nonnegative
    (GF16InvInput.mk (aesCoreInverseInput a w.1) w.2.1) s.2.1
  have h2 := aes_core_mul_nonnegative w.2.1 a.2 w.2.2.1 s.2.2.1
  have h3 := aes_core_mul_nonnegative w.2.1 a.1 w.2.2.2 s.2.2.2
  unfold aesCoreAtomicEnergy at h
  have p := aes_core_mul_zero_sound a.2 a.1 w.1 s.1 (by omega)
  have i := currentGF16_zero_sound
    (GF16InvInput.mk (aesCoreInverseInput a w.1) w.2.1) s.2.1 (by omega)
  have c := aes_core_mul_zero_sound w.2.1 a.2 w.2.2.1 s.2.2.1 (by omega)
  have d := aes_core_mul_zero_sound w.2.1 a.1 w.2.2.2 s.2.2.2 (by omega)
  change w.2.1 = gf16Inv (aesCoreInverseInput a w.1) at i
  rw [p] at i
  rw [i] at c d
  exact Prod.ext p (Prod.ext i (Prod.ext c d))

theorem aes_core_atomic_canonical_output (a : GF256) :
    aesCoreAtomicOutput (aesCoreAtomicCanonical a) = gf256Inv a := by
  simp only [aesCoreAtomicOutput, aesCoreAtomicCanonical, aes_core_mul_canonical_output]
  rw [aes_core_inverse_input, ← gf16_source_inv_correct]
  exact tower_code_inverse_gf256_correct a

theorem aes_core_atomic_witness_complete (a : GF256) :
    aesCoreAtomicEnergy a (aesCoreAtomicCanonical a)
      (aesCoreAtomicWitness a (aesCoreAtomicCanonical a)) = 0 := by
  simp only [aesCoreAtomicEnergy, aesCoreAtomicCanonical, aesCoreAtomicWitness]
  rw [aes_core_mul_witness_complete, currentGF16_witness_complete _ rfl,
    aes_core_mul_witness_complete, aes_core_mul_witness_complete]
  rfl

/-- A single simultaneous choice of all 22 wires and 19 witnesses, with both
    directions against the independent field inverse, for every input/output. -/
theorem aes_core_atomic_encodes (a y : GF256) :
    (∃ (w : AesCoreAtomicWires) (s : AesCoreAtomicWitness),
      aesCoreAtomicEnergy a w s = 0 ∧ aesCoreAtomicOutput w = y) ↔
      y = gf256Inv a := by
  constructor
  · rintro ⟨w,s,h,hy⟩
    rw [aes_core_atomic_zero_sound a w s h] at hy
    exact hy.symm.trans (aes_core_atomic_canonical_output a)
  · intro hy
    refine ⟨aesCoreAtomicCanonical a, aesCoreAtomicWitness a (aesCoreAtomicCanonical a),
      aes_core_atomic_witness_complete a, ?_⟩
    exact (aes_core_atomic_canonical_output a).trans hy.symm

end CryptoQUBO
