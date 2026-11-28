module
public import Mathlib.Data.Finset.Fold
public import Mathlib.Data.Finset.SymmDiff
public import Mathlib.Data.List.Nodup
public import Mathlib.Data.Nat.Bitwise

/-! Exact finite proposal selection and truth preservation of an XOR row write. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false

namespace CryptoQUBO
open scoped symmDiff

def CurrentXorSourceProxyCost := Int × Int × Int

def CurrentXorSearchProposal (size : Nat) := CurrentXorSourceProxyCost × Fin size × Nat

def currentXorSearchProposalLess {size : Nat} (left right : CurrentXorSearchProposal size) : Bool :=
  decide (left.1.1<right.1.1 ∨ left.1.1=right.1.1 ∧
    (left.1.2.1<right.1.2.1 ∨ left.1.2.1=right.1.2.1 ∧
      (left.1.2.2<right.1.2.2 ∨ left.1.2.2=right.1.2.2 ∧
        (left.2.1.val<right.2.1.val ∨ left.2.1.val=right.2.1.val ∧ left.2.2<right.2.2))))

def currentXorSearchProposalMin {size : Nat} : List (CurrentXorSearchProposal size) →
    Option (CurrentXorSearchProposal size)
  | [] => none
  | first::rest =>
    match currentXorSearchProposalMin rest with
    | none => some first
    | some best => some (if currentXorSearchProposalLess best first then best else first)

private theorem proposal_irrefl {size : Nat} (a : CurrentXorSearchProposal size) :
    currentXorSearchProposalLess a a = false := by
  simp [currentXorSearchProposalLess]

private theorem proposal_asymm {size : Nat} {a b : CurrentXorSearchProposal size}
    (less : currentXorSearchProposalLess a b = true) :
    currentXorSearchProposalLess b a = false := by
  simp only [currentXorSearchProposalLess, decide_eq_true_eq, decide_eq_false_iff_not] at *
  omega

private theorem proposal_not_less_trans {size : Nat} {a b c : CurrentXorSearchProposal size}
    (ab : currentXorSearchProposalLess a b = false)
    (bc : currentXorSearchProposalLess b c = false) :
    currentXorSearchProposalLess a c = false := by
  simp only [currentXorSearchProposalLess, decide_eq_false_iff_not] at *
  omega

private theorem proposal_empty_of_none {size : Nat} (xs : List (CurrentXorSearchProposal size))
    (none_result : currentXorSearchProposalMin xs = none) : xs = [] := by
  cases xs with
  | nil => rfl
  | cons first rest =>
    rw [currentXorSearchProposalMin] at none_result
    cases h : currentXorSearchProposalMin rest <;> simp [h] at none_result

theorem current_xor_search_proposal_min_correct {size : Nat}
    (proposals : List (CurrentXorSearchProposal size)) (chosen : CurrentXorSearchProposal size)
    (success : currentXorSearchProposalMin proposals=some chosen) :
    chosen∈proposals ∧ ∀ proposal∈proposals,currentXorSearchProposalLess proposal chosen=false := by
  induction proposals generalizing chosen with
  | nil => cases success
  | cons first tail ih =>
    cases selected : currentXorSearchProposalMin tail with
    | none =>
      have same : first = chosen := by
        simpa [currentXorSearchProposalMin, selected] using success
      subst chosen
      simp only [proposal_empty_of_none tail selected, List.mem_singleton]
      exact ⟨True.intro, fun _ h => h.symm ▸ proposal_irrefl first⟩
    | some best =>
      obtain ⟨inside, minimal⟩ := ih best selected
      cases order : currentXorSearchProposalLess best first with
      | false =>
        have same : first = chosen := by
          simpa [currentXorSearchProposalMin, selected, order] using success
        subst chosen
        refine ⟨List.mem_cons_self, ?_⟩
        intro a ha
        rcases List.mem_cons.mp ha with rfl | ha
        · exact proposal_irrefl _
        · exact proposal_not_less_trans (minimal a ha) order
      | true =>
        have same : best = chosen := by
          simpa [currentXorSearchProposalMin, selected, order] using success
        subst chosen
        refine ⟨List.mem_cons_of_mem first inside, ?_⟩
        intro a ha
        rcases List.mem_cons.mp ha with rfl | ha
        · exact proposal_asymm order
        · exact minimal a ha

theorem currentXorCommutative : Std.Commutative Bool.xor := ⟨Bool.xor_comm⟩
theorem currentXorAssociative : Std.Associative Bool.xor := ⟨Bool.xor_assoc⟩

def currentXorSetParity (names : Finset String) (value : String → Bool) : Bool :=
  @Finset.fold String Bool Bool.xor currentXorCommutative currentXorAssociative false value names

def currentAffineRowTruth (row : Finset String × Bool) (value : String → Bool) : Prop :=
  currentXorSetParity row.1 value=row.2

def currentAffineAddRows (row pivot : Finset String × Bool) : Finset String × Bool :=
  (row.1 ∆ pivot.1,Bool.xor row.2 pivot.2)

theorem current_xor_set_symmDiff_parity (left right : Finset String) (value : String → Bool) :
    currentXorSetParity (left ∆ right) value=
      Bool.xor (currentXorSetParity left value) (currentXorSetParity right value) := by
  let := currentXorCommutative
  let := currentXorAssociative
  have union_eq : (left ∆ right) ∪ (left ∩ right) = left ∪ right :=
    symmDiff_sup_inf left right
  have inter_eq : (left ∆ right) ∩ (left ∩ right) = ∅ :=
    disjoint_iff.mp (disjoint_symmDiff_inf left right)
  have split := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left ∆ right) (s₂ := left ∩ right) (b₁ := false) (b₂ := false)
  have pair := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left) (s₂ := right) (b₁ := false) (b₂ := false)
  rw [union_eq, inter_eq, Finset.fold_empty, Bool.xor_false] at split
  rw [split] at pair
  simpa only [currentXorSetParity, Bool.xor_assoc, Bool.xor_self, Bool.xor_false] using pair

theorem current_affine_row_addition (row pivot : Finset String × Bool)
    (value : String → Bool) (hp : currentAffineRowTruth pivot value) :
    currentAffineRowTruth (currentAffineAddRows row pivot) value ↔
      currentAffineRowTruth row value := by
  change currentXorSetParity pivot.1 value = pivot.2 at hp
  change currentXorSetParity (row.1 ∆ pivot.1) value = Bool.xor row.2 pivot.2 ↔
    currentXorSetParity row.1 value = row.2
  rw [current_xor_set_symmDiff_parity, hp, Bool.xor_left_inj]

def currentXorNameMaskDecode (names : List String) (mask : Nat) : List String :=
  ((List.range names.length).filter (fun position => mask.testBit position)).map
    (fun position => names[position]!)

private theorem decoded_mem (names : List String) (distinct : names.Nodup) (mask : Nat) (x : String) :
    x ∈ currentXorNameMaskDecode names mask ↔ x ∈ names ∧ mask.testBit (names.idxOf x) = true := by
  unfold currentXorNameMaskDecode
  rw [List.mem_map]
  constructor
  · rintro ⟨i, hi, hx⟩
    have ⟨hRange, hBit⟩ := List.mem_filter.mp hi
    have hBound := List.mem_range.mp hRange
    rw [getElem!_pos names i hBound] at hx
    rw [← hx, distinct.idxOf_getElem i hBound]
    exact ⟨List.getElem_mem hBound, hBit⟩
  · rintro ⟨inside, bit⟩
    have hBound := List.idxOf_lt_length_of_mem inside
    refine ⟨names.idxOf x, List.mem_filter.mpr ⟨List.mem_range.mpr hBound, bit⟩, ?_⟩
    rw [getElem!_pos names _ hBound]
    exact List.getElem_idxOf _

private theorem decoded_xor (names : List String) (distinct : names.Nodup) (left right : Nat) :
    (currentXorNameMaskDecode names (left ^^^ right)).toFinset =
      (currentXorNameMaskDecode names left).toFinset ∆ (currentXorNameMaskDecode names right).toFinset := by
  ext x
  simp only [List.mem_toFinset, Finset.mem_symmDiff, decoded_mem names distinct, Nat.testBit_xor]
  by_cases h : x ∈ names
  · cases left.testBit (names.idxOf x) <;> cases right.testBit (names.idxOf x) <;> simp [h]
  · simp [h]

def CurrentXorSearchRows (size : Nat) := Fin size → Nat × Bool

def currentXorSearchEquation (names : List String) (row : Nat × Bool) : Finset String × Bool :=
  ((currentXorNameMaskDecode names row.1).toFinset,row.2)

def CurrentXorSearchTruth {size : Nat} (names : List String) (rows : CurrentXorSearchRows size)
    (value : String → Bool) : Prop :=
  ∀ index,currentAffineRowTruth (currentXorSearchEquation names (rows index)) value

def currentXorSearchRowWrite {size : Nat} (rows : CurrentXorSearchRows size)
    (target source : Fin size) : CurrentXorSearchRows size :=
  fun index => if index=target then ((rows target).1 ^^^ (rows source).1,
    Bool.xor (rows target).2 (rows source).2) else rows index

theorem current_xor_search_row_write_truth {size : Nat} (names : List String)
    (distinct : names.Nodup) (rows : CurrentXorSearchRows size)
    (target source : Fin size) (different : source≠target) (value : String → Bool) :
    CurrentXorSearchTruth names (currentXorSearchRowWrite rows target source) value ↔
      CurrentXorSearchTruth names rows value := by
  let newRows := currentXorSearchRowWrite rows target source
  have preserved {i : Fin size} (hi : i ≠ target) : newRows i = rows i := by
    simp [newRows, currentXorSearchRowWrite, hi]
  have replaced : currentXorSearchEquation names (newRows target) =
      currentAffineAddRows (currentXorSearchEquation names (rows target))
        (currentXorSearchEquation names (rows source)) := by
    simp [newRows, currentXorSearchRowWrite, currentXorSearchEquation, currentAffineAddRows,
      decoded_xor names distinct]
  change CurrentXorSearchTruth names newRows value ↔ CurrentXorSearchTruth names rows value
  constructor
  · intro truth i
    by_cases hi : i = target
    · subst i
      have pivot := truth source
      rw [preserved different] at pivot
      have combined := truth target
      rw [replaced] at combined
      exact (current_affine_row_addition _ _ _ pivot).mp combined
    · simpa only [preserved hi] using truth i
  · intro truth i
    by_cases hi : i = target
    · subst i
      rw [replaced]
      exact (current_affine_row_addition _ _ _ (truth source)).mpr (truth target)
    · simpa only [preserved hi] using truth i

end CryptoQUBO
