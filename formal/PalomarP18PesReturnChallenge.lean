module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Nat.Bitwise

/-! P18 producer width and recovery of a zero from the exact returned-mask stage. -/
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO

def pesProducerWidth (n : Nat) : Nat := if n=1 then 0 else (n-1).log2

theorem current_pes_producer_width_floor_log (n : Nat) :
    pesProducerWidth n=(n-1).log2 := by
  unfold pesProducerWidth
  split
  · rename_i h
    subst n
    rfl
  · rfl

theorem pesProducerWidth_small (n : Nat) (h : n ≤ 2) : pesProducerWidth n = 0 := by
  rw [current_pes_producer_width_floor_log]
  have casesN : n = 0 ∨ n = 1 ∨ n = 2 := by omega
  rcases casesN with rfl | rfl | rfl <;> rfl

def pesEveryOther {α : Type} : List α → List α
  | [] => []
  | [a] => [a]
  | a::_::tail => a::pesEveryOther tail

def pesMaskBits (width mask : Nat) : Fin width → Bool :=
  fun j => mask.testBit j.val

def pesSubcheckRow (width : Nat) (score : Nat → Nat → Int) (p : Nat) : List Int :=
  (List.range (2^width)).map (score p)

def pesOddMaskList (width n : Nat) (score : Nat → Nat → Int) : List Nat :=
  (pesEveryOther (((List.range (n+1)).map (pesSubcheckRow width score)).drop 1)).map
    (fun row => row.idxOf 0)

def pesMaskColumn (width : Nat) (masks : List Nat) (j : Fin width) : Finset Nat :=
  ((Finset.range masks.length).filter (fun i => (masks[i]?.getD 0 &&& 2^j.val) ≠ 0)).image
    (fun i => 2*i+1)

private theorem everyOtherRange {α : Type} (f : Nat → α) (start count : Nat) :
    pesEveryOther ((List.range' start count).map f) =
      (List.range ((count+1)/2)).map (fun i => f (start+2*i)) := by
  induction count using Nat.strong_induction_on generalizing start with
  | h count ih =>
    cases count with
    | zero => rfl
    | succ count =>
      cases count with
      | zero => simp [List.range'_succ, pesEveryOther]
      | succ count =>
        have hcount : (count+1+1+1)/2 = (count+1)/2+1 := by omega
        rw [hcount, List.range_eq_range', List.range'_succ]
        simp only [List.range'_succ, List.map_cons, pesEveryOther]
        rw [ih count (by omega), List.range_eq_range']
        congr 1
        apply List.ext_getElem
        · simp
        · intro i li ri
          simp only [List.getElem_map, List.getElem_range']
          congr 1
          omega

private theorem oddMasksFormula (width n : Nat) (score : Nat → Nat → Int) :
    pesOddMaskList width n score =
      (List.range ((n+1)/2)).map (fun i => (pesSubcheckRow width score (2*i+1)).idxOf 0) := by
  have dropOne : (List.range (n+1)).drop 1 = List.range' 1 n := by
    rw [List.range_eq_range', List.range'_succ]
    rfl
  unfold pesOddMaskList
  rw [← List.map_drop, dropOne, everyOtherRange, List.map_map]
  simp [Function.comp_def, Nat.add_comm]

private theorem columnBit (width : Nat) (masks : List Nat) (j : Fin width)
    (i mask : Nat) (lookup : masks[i]? = some mask) :
    decide (2*i+1 ∈ pesMaskColumn width masks j) = mask.testBit j.val := by
  have hi : i < masks.length := by
    by_contra h
    simp [List.getElem?_eq_none (by omega : masks.length ≤ i)] at lookup
  have reads : 2*i+1 ∈ pesMaskColumn width masks j ↔ mask.testBit j.val = true := by
    unfold pesMaskColumn
    simp only [Finset.mem_image, Finset.mem_filter, Finset.mem_range]
    constructor
    · rintro ⟨k, ⟨_, bit⟩, he⟩
      have same : k = i := by omega
      subst k
      simpa [lookup, Nat.and_two_pow] using bit
    · intro h
      exact ⟨i, ⟨hi, by simp [lookup, Nat.and_two_pow, h]⟩, rfl⟩
  cases h : mask.testBit j.val <;> simp [reads, h]

/-- For the subcheck score used to form the returned sets, a single zero entry in
the odd row suffices to identify the bits that the returned columns reconstruct. -/
theorem pes_returned_mask_recovers_zero (width n p : Nat) (score : Nat → Nat → Int)
    (hp : 1 ≤ p) (hpn : p ≤ n) (hodd : p % 2 = 1)
    (witness : ∃ s < 2^width, score p s = 0) :
    ∃ mask < 2^width, score p mask = 0 ∧
      (fun j => decide (p ∈ pesMaskColumn width (pesOddMaskList width n score) j)) =
        pesMaskBits width mask := by
  let i := (p-1)/2
  have hindex : 2*i+1 = p := by dsimp [i]; omega
  have hi : i < (n+1)/2 := by omega
  obtain ⟨s, hs, hz⟩ := witness
  let row := pesSubcheckRow width score p
  have memZero : 0 ∈ row := List.mem_map.mpr ⟨s, List.mem_range.mpr hs, hz⟩
  let mask := row.idxOf 0
  have rowLen : row.length = 2^width := by simp [row, pesSubcheckRow]
  have maskInRow : mask < row.length := List.idxOf_lt_length_of_mem memZero
  have maskBounds : mask < 2^width := rowLen ▸ maskInRow
  have readsZero : score p mask = 0 := by
    have atIndex : row[mask] = 0 := List.getElem_idxOf maskInRow
    have atOption : row[mask]? = some 0 := by
      rw [List.getElem?_eq_getElem maskInRow, atIndex]
    change ((List.range (2^width)).map (score p))[mask]? = some 0 at atOption
    rw [List.getElem?_map, List.getElem?_range maskBounds] at atOption
    exact Option.some.inj atOption
  have lookup : (pesOddMaskList width n score)[i]? = some mask := by
    rw [oddMasksFormula, List.getElem?_map, List.getElem?_range hi]
    simp [hindex, mask, row]
  refine ⟨mask, maskBounds, readsZero, ?_⟩
  funext j
  simpa [hindex, pesMaskBits] using columnBit width _ j i mask lookup

/-- Reconstruction for a subcheck row that evaluates the actual masked energy. -/
theorem pes_returned_bits_zero (width n p : Nat) (score : Nat → Nat → Int)
    (energy : Nat → (Fin width → Bool) → Int)
    (scores : ∀ q mask, score q mask = -(energy q (pesMaskBits width mask)))
    (hp : 1 ≤ p) (hpn : p ≤ n) (hodd : p % 2 = 1)
    (witness : ∃ mask < 2^width, energy p (pesMaskBits width mask) = 0) :
    energy p (fun j => decide (p ∈ pesMaskColumn width (pesOddMaskList width n score) j)) = 0 := by
  obtain ⟨mask, hm, he⟩ := witness
  obtain ⟨r, _, zero, hbits⟩ :=
    pes_returned_mask_recovers_zero width n p score hp hpn hodd ⟨mask, hm, by simp [scores, he]⟩
  rw [hbits]
  have h := scores p r
  omega

end CryptoQUBO
