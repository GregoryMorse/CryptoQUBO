module
public import CryptoQUBO.OlderTableCore
public import Mathlib.Data.Finset.Powerset
public import Mathlib.Data.Finset.Fold
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO
open scoped BigOperators
abbrev TableFeature := Fin 16 → Fin 11 → Int
abbrev TableCoefficients := Fin 11 → Int
abbrev WeightedTableRows := List (Int × Fin 16)
def tableVectorEnergy (f : TableFeature) (q : TableCoefficients) (i : Fin 16) : Int :=
  ∑ j, f i j * q j
def tableWeightedCoefficient (f : TableFeature) (ts : WeightedTableRows) (j : Fin 11) : Int :=
  (ts.map (fun t => t.1 * f t.2 j)).sum
def tableWeightedEnergy (f : TableFeature) (ts : WeightedTableRows) (q : TableCoefficients) : Int :=
  (ts.map (fun t => t.1 * tableVectorEnergy f q t.2)).sum
def tableNonconstantIndex (i : Fin 10) : Fin 11 := ⟨i.val, by omega⟩
def tableVectorSupport (q : TableCoefficients) : Finset (Fin 10) :=
  Finset.univ.filter (fun i => q (tableNonconstantIndex i) ≠ 0)
structure TableSupportCertificate where
  support : Finset (Fin 10)
  positive : WeightedTableRows
  zero : WeightedTableRows

def TableSupportCertificate.Checked (f : TableFeature) (z b : Finset (Fin 16))
    (c : TableSupportCertificate) : Prop :=
  (∀ t ∈ c.positive, 0 ≤ t.1) ∧
  (∀ t ∈ c.zero, t.2 ∈ z) ∧
  (∃ t ∈ c.positive, 0 < t.1 ∧ t.2 ∈ b) ∧
  (∀ j : Fin 11, (j.val = 10 ∨ ∃ i ∈ c.support, j = tableNonconstantIndex i) →
    tableWeightedCoefficient f c.positive j = tableWeightedCoefficient f c.zero j)

def tableActiveColumn (c : TableSupportCertificate) (j : Fin 11) : Bool :=
  decide (j.val = 10 ∨ ∃ i ∈ c.support, j.val = i.val)

def tableCertificateCheck (f : TableFeature) (z b : Finset (Fin 16))
    (c : TableSupportCertificate) : Bool :=
  c.positive.all (fun t => decide (0 ≤ t.1)) &&
  c.zero.all (fun t => decide (t.2 ∈ z)) &&
  c.positive.any (fun t => decide (0 < t.1 ∧ t.2 ∈ b)) &&
  (List.ofFn (fun j : Fin 11 => !tableActiveColumn c j ||
    decide (tableWeightedCoefficient f c.positive j =
      tableWeightedCoefficient f c.zero j))).all id

theorem table_certificate_check_sound (f : TableFeature) (z b : Finset (Fin 16))
    (c : TableSupportCertificate) (h : tableCertificateCheck f z b c = true) :
    c.Checked f z b := by
  simp only [tableCertificateCheck, Bool.and_eq_true] at h
  rcases h with ⟨⟨⟨hp, hz⟩, he⟩, hc⟩
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro t ht
    simpa using (List.all_eq_true.mp hp) t ht
  · intro t ht
    simpa using (List.all_eq_true.mp hz) t ht
  · obtain ⟨t, ht, he⟩ := List.any_eq_true.mp he
    exact ⟨t, ht, of_decide_eq_true he⟩
  · intro j hj
    have ha : tableActiveColumn c j = true := by
      rcases hj with hj | ⟨i, hi, hij⟩
      · simp [tableActiveColumn, hj]
      · have hiv : j.val = i.val := congrArg Fin.val hij
        simp only [tableActiveColumn, decide_eq_true_eq]
        exact Or.inr ⟨i, hi, hiv⟩
    have hh := (List.all_eq_true.mp hc) _ (List.mem_ofFn.mpr ⟨j, rfl⟩)
    simpa [ha] using hh

theorem table_certificate_list_sound (f : TableFeature) (z b : Finset (Fin 16))
    (cs : List TableSupportCertificate)
    (h : cs.all (tableCertificateCheck f z b) = true) :
    ∀ c ∈ cs, c.Checked f z b := by
  intro c hc
  exact table_certificate_check_sound f z b c ((List.all_eq_true.mp h) c hc)

def tableCertificateCoverageCheck (cs : List TableSupportCertificate) (k : Nat) : Bool :=
  decide (∀ s ∈ (Finset.univ : Finset (Fin 10)).powersetCard k,
    cs.any (fun c => decide (c.support = s)) = true)

theorem table_certificate_coverage_check_sound (cs : List TableSupportCertificate) (k : Nat)
    (h : tableCertificateCoverageCheck cs k = true) :
    ∀ s : Finset (Fin 10), s.card = k → ∃ c ∈ cs, c.support = s := by
  intro s hs
  have hm : s ∈ (Finset.univ : Finset (Fin 10)).powersetCard k :=
    Finset.mem_powersetCard.mpr ⟨Finset.subset_univ s, hs⟩
  have hh := (of_decide_eq_true h) s hm
  obtain ⟨c, hc, he⟩ := List.any_eq_true.mp hh
  exact ⟨c, hc, of_decide_eq_true he⟩

def tableSupportListCoverageCheck (ss : List (Finset (Fin 10))) (k : Nat) : Bool :=
  ((Finset.univ : Finset (Fin 10)).powersetCard k).fold (· && ·) true
    (fun s => ss.any (fun t => decide (t = s)))

theorem table_boolean_fold_sound {α : Type} [DecidableEq α] (s : Finset α) (f : α → Bool)
    (h : s.fold (· && ·) true f = true) : ∀ i ∈ s, f i = true := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    rw [Finset.fold_insert ha] at h
    have hh := (Bool.and_eq_true _ _).mp h
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · exact hh.1
    · exact ih hh.2 i hi

theorem table_certificate_cover_from_support_list (cs : List TableSupportCertificate)
    (ss : List (Finset (Fin 10))) (k : Nat)
    (hmap : cs.map TableSupportCertificate.support = ss)
    (h : tableSupportListCoverageCheck ss k = true) :
    ∀ s : Finset (Fin 10), s.card = k → ∃ c ∈ cs, c.support = s := by
  intro s hs
  have hm : s ∈ (Finset.univ : Finset (Fin 10)).powersetCard k :=
    Finset.mem_powersetCard.mpr ⟨Finset.subset_univ s, hs⟩
  obtain ⟨t, ht, he⟩ := List.any_eq_true.mp (table_boolean_fold_sound _ _ h s hm)
  have hts : t = s := of_decide_eq_true he
  have hsm : s ∈ cs.map TableSupportCertificate.support := by
    rw [hmap, ← hts]
    exact ht
  obtain ⟨c, hc, he⟩ := List.mem_map.mp hsm
  exact ⟨c, hc, he⟩

theorem table_weighted_energy_coefficients (f : TableFeature) (ts : WeightedTableRows)
    (q : TableCoefficients) :
    tableWeightedEnergy f ts q = ∑ j, tableWeightedCoefficient f ts j * q j := by
  induction ts with
  | nil => simp [tableWeightedEnergy, tableWeightedCoefficient]
  | cons t ts ih =>
    simp only [tableWeightedEnergy, List.map_cons, List.sum_cons] at *
    rw [ih]
    simp only [tableWeightedCoefficient, List.map_cons, List.sum_cons, add_mul,
      Finset.sum_add_distrib, tableVectorEnergy, Finset.mul_sum, mul_assoc]

theorem table_list_sum_positive (ts : List Int)
    (hn : ∀ v ∈ ts, 0 ≤ v) (hp : ∃ v ∈ ts, 0 < v) : 0 < ts.sum := by
  induction ts with
  | nil => simpa using hp
  | cons v ts ih =>
    have hv := hn v (by simp)
    have ht : 0 ≤ ts.sum := List.sum_nonneg (fun w hw => hn w (by simp [hw]))
    rcases hp with ⟨w, hw, hwpos⟩
    simp only [List.mem_cons] at hw
    simp only [List.sum_cons]
    rcases hw with rfl | hw
    · omega
    · have hh := ih (fun a ha => hn a (by simp [ha])) ⟨w, hw, hwpos⟩
      omega

theorem table_support_certificate_impossible (f : TableFeature) (z b : Finset (Fin 16))
    (c : TableSupportCertificate) (hc : c.Checked f z b) (q : TableCoefficients)
    (hs : tableVectorSupport q ⊆ c.support)
    (hn : ∀ i, 0 ≤ tableVectorEnergy f q i)
    (hz : ∀ i ∈ z, tableVectorEnergy f q i = 0)
    (hb : ∀ i ∈ b, 0 < tableVectorEnergy f q i) : False := by
  rcases hc with ⟨hcpos, hczero, hcex, hccoeff⟩
  have heq : tableWeightedEnergy f c.positive q = tableWeightedEnergy f c.zero q := by
    rw [table_weighted_energy_coefficients, table_weighted_energy_coefficients]
    apply Finset.sum_congr rfl
    intro j _
    by_cases hj : j.val = 10 ∨ ∃ i ∈ c.support, j = tableNonconstantIndex i
    · rw [hccoeff j hj]
    · have hjlt : j.val < 10 := by omega
      let i : Fin 10 := ⟨j.val, hjlt⟩
      have hij : tableNonconstantIndex i = j := by apply Fin.ext; rfl
      have hi : i ∉ c.support := by
        intro hi; exact hj (Or.inr ⟨i, hi, hij.symm⟩)
      have hq : q j = 0 := by
        by_contra hq
        have him : i ∈ tableVectorSupport q := by simp [tableVectorSupport, hij, hq]
        exact hi (hs him)
      simp [hq]
  have hzsum : tableWeightedEnergy f c.zero q = 0 := by
    unfold tableWeightedEnergy
    apply List.sum_eq_zero
    intro v hv
    obtain ⟨t, ht, rfl⟩ := List.mem_map.mp hv
    simp [hz t.2 (hczero t ht)]
  have hpsum : 0 < tableWeightedEnergy f c.positive q := by
    apply table_list_sum_positive
    · intro v hv
      obtain ⟨t, ht, rfl⟩ := List.mem_map.mp hv
      exact Int.mul_nonneg (hcpos t ht) (hn t.2)
    · obtain ⟨t, ht, htp, htb⟩ := hcex
      exact ⟨_, List.mem_map.mpr ⟨t, ht, rfl⟩, Int.mul_pos htp (hb t.2 htb)⟩
  omega

theorem table_support_family_lower_bound (f : TableFeature) (z b : Finset (Fin 16))
    (cs : List TableSupportCertificate) (k : Nat) (hk : k ≤ 10)
    (hcheck : ∀ c ∈ cs, c.Checked f z b)
    (hcover : ∀ s : Finset (Fin 10), s.card = k → ∃ c ∈ cs, c.support = s)
    (q : TableCoefficients) (hn : ∀ i, 0 ≤ tableVectorEnergy f q i)
    (hz : ∀ i ∈ z, tableVectorEnergy f q i = 0)
    (hb : ∀ i ∈ b, 0 < tableVectorEnergy f q i) :
    k < (tableVectorSupport q).card := by
  by_contra h
  have hle : (tableVectorSupport q).card ≤ k := by omega
  obtain ⟨s, hs, _, hsk⟩ := Finset.exists_subsuperset_card_eq
    (Finset.subset_univ (tableVectorSupport q)) hle (by simpa using hk)
  obtain ⟨c, hc, hcs⟩ := hcover s hsk
  exact table_support_certificate_impossible f z b c (hcheck c hc) q (hcs ▸ hs) hn hz hb

theorem table_certificate_cover_from_supports (cs : List TableSupportCertificate) (k : Nat)
    (h : (cs.map TableSupportCertificate.support).toFinset =
      (Finset.univ : Finset (Fin 10)).powersetCard k) :
    ∀ s : Finset (Fin 10), s.card = k → ∃ c ∈ cs, c.support = s := by
  intro s hs
  have hm : s ∈ (cs.map TableSupportCertificate.support).toFinset := by
    rw [h]
    exact Finset.mem_powersetCard.mpr ⟨Finset.subset_univ s, hs⟩
  obtain ⟨c, hc, hcs⟩ := List.mem_map.mp (List.mem_toFinset.mp hm)
  exact ⟨c, hc, hcs⟩
end CryptoQUBO
