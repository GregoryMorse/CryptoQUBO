module
public import CryptoQUBO.OlderSynthesisErrata
@[expose] public section
namespace CryptoQUBO

/-- Integer multiplication is the printed Boolean AND relation. -/
theorem older_synthesis_boolean_product_exact (a b s : Bool) :
    bit s=bit a*bit b ↔ s=(a&&b) := by
  cases a <;> cases b <;> cases s <;> decide

/-- The three literal Fortet rows are equivalent to the printed product. -/
theorem older_synthesis_fortet_product_exact (a b s : Bool) :
    (bit s≤bit a ∧ bit s≤bit b ∧ bit a+bit b-1≤bit s) ↔
      bit s=bit a*bit b := by
  rw [older_synthesis_fortet_exact,older_synthesis_boolean_product_exact]

/-- Keep the printed signed coefficient domain on both sides, for every C. -/
theorem older_synthesis_signed_product_domain (s : Bool) (c w C : Int) :
    (-C≤c ∧ c≤C ∧
      (-w-C*bit s≤0 ∧ -w+C*bit s+c≤C ∧
        w-C*bit s≤0 ∧ w+C*bit s-c≤C)) ↔
    (-C≤c ∧ c≤C ∧ w=c*bit s) := by
  constructor
  · rintro ⟨hl,hu,rows⟩
    exact ⟨hl,hu,(older_synthesis_mccormick_exact s c w C hl hu).mp rows⟩
  · rintro ⟨hl,hu,product⟩
    exact ⟨hl,hu,(older_synthesis_mccormick_exact s c w C hl hu).mpr product⟩

end CryptoQUBO
