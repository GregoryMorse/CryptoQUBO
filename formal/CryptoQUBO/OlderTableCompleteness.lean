module
public import CryptoQUBO.OlderRequiredTables
@[expose] public section
namespace CryptoQUBO

def olderRequiredTableIndices : List Nat := [105,107,109,111,121,123,125,127,150,151,158,159,182,183,190,191,214,215,222,223,233,235,237,239,246,247,249,251,253,254]

set_option maxRecDepth 8000 in
theorem older_required_table_indices_exact :
    ternaryRequiredMasks.map Fin.val = olderRequiredTableIndices := by decide

theorem older_required_table_indices_nodup : olderRequiredTableIndices.Nodup := by decide

theorem older_required_table_indices_count : olderRequiredTableIndices.length = 30 := by decide

theorem older_required_tables_complete (mask : TernaryMask)
    (hmask : ternaryNeedsAuxiliary mask) : ternaryOneAuxiliary mask := by
  have hm := (ternary_required_mask_membership mask).mpr hmask
  have hv : mask.val ∈ ternaryRequiredMasks.map Fin.val := List.mem_map.mpr ⟨mask,hm,rfl⟩
  rw [older_required_table_indices_exact] at hv
  simp only [olderRequiredTableIndices,List.mem_cons,List.not_mem_nil,or_false] at hv
  rcases hv with h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h | h
  · have heq : mask = (105 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable01_one_auxiliary
  · have heq : mask = (107 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable02_one_auxiliary
  · have heq : mask = (109 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable03_one_auxiliary
  · have heq : mask = (111 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable04_one_auxiliary
  · have heq : mask = (121 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable05_one_auxiliary
  · have heq : mask = (123 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable06_one_auxiliary
  · have heq : mask = (125 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable07_one_auxiliary
  · have heq : mask = (127 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable08_one_auxiliary
  · have heq : mask = (150 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable09_one_auxiliary
  · have heq : mask = (151 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable10_one_auxiliary
  · have heq : mask = (158 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable11_one_auxiliary
  · have heq : mask = (159 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable12_one_auxiliary
  · have heq : mask = (182 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable13_one_auxiliary
  · have heq : mask = (183 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable14_one_auxiliary
  · have heq : mask = (190 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable15_one_auxiliary
  · have heq : mask = (191 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable16_one_auxiliary
  · have heq : mask = (214 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable17_one_auxiliary
  · have heq : mask = (215 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable18_one_auxiliary
  · have heq : mask = (222 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable19_one_auxiliary
  · have heq : mask = (223 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable20_one_auxiliary
  · have heq : mask = (233 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable21_one_auxiliary
  · have heq : mask = (235 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable22_one_auxiliary
  · have heq : mask = (237 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable23_one_auxiliary
  · have heq : mask = (239 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable24_one_auxiliary
  · have heq : mask = (246 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable25_one_auxiliary
  · have heq : mask = (247 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable26_one_auxiliary
  · have heq : mask = (249 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable27_one_auxiliary
  · have heq : mask = (251 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable28_one_auxiliary
  · have heq : mask = (253 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable29_one_auxiliary
  · have heq : mask = (254 : TernaryMask) := Fin.ext h
    subst mask
    exact olderRequiredTable30_one_auxiliary

theorem ternary_minimum_one_auxiliary_classification (mask : TernaryMask) :
    ternaryMinimumOneAuxiliary mask ↔ ternaryNeedsAuxiliary mask := by
  constructor
  · intro h
    by_cases hm : ternaryNeedsAuxiliary mask
    · exact hm
    · exact False.elim (h.2 ((ternary_no_auxiliary_classification mask).mpr hm))
  · intro h
    exact ⟨older_required_tables_complete mask h,ternary_required_no_auxiliary mask h⟩

theorem ternary_zero_or_one_auxiliary_complete (mask : TernaryMask) :
    ternaryNoAuxiliary mask ∨ ternaryMinimumOneAuxiliary mask := by
  by_cases h : ternaryNeedsAuxiliary mask
  · exact Or.inr ((ternary_minimum_one_auxiliary_classification mask).mpr h)
  · exact Or.inl ((ternary_no_auxiliary_classification mask).mpr h)

end CryptoQUBO
