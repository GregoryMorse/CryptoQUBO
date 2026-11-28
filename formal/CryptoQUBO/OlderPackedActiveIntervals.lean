module
public import CryptoQUBO.OlderPackedCoefficientRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def olderSourceBlockStart {α β : Type} (l : List α) (f : α → List β) (k : Nat) : Nat :=
  ((l.take k).map (fun a=>(f a).length)).sum

theorem older_source_block_start_zero {α β : Type} (l : List α) (f : α → List β) :
    olderSourceBlockStart l f 0=0 := by simp [olderSourceBlockStart]

theorem older_source_block_start_cons {α β : Type} (a : α) (l : List α) (f : α → List β) (k : Nat) :
    olderSourceBlockStart (a::l) f (k+1)=(f a).length+olderSourceBlockStart l f k := by
  simp [olderSourceBlockStart]

theorem older_source_block_start_step {α β : Type} (l : List α) (f : α → List β) (k : Fin l.length) :
    olderSourceBlockStart l f (k.val+1)=olderSourceBlockStart l f k.val+(f (l.get k)).length := by
  induction l with
  | nil => exact Fin.elim0 k
  | cons a l ih =>
    refine Fin.cases ?_ ?_ k
    · simp [olderSourceBlockStart]
    · intro j
      simpa [older_source_block_start_cons,Nat.add_assoc] using congrArg ((f a).length+·) (ih j)

theorem older_source_block_start_total {α β : Type} (l : List α) (f : α → List β) :
    olderSourceBlockStart l f l.length=(l.flatMap f).length := by
  induction l with
  | nil => rfl
  | cons a l ih => simp [olderSourceBlockStart,List.flatMap_cons,← ih,olderSourceBlockStart]

theorem older_source_block_segment_bound {α β : Type} (l : List α) (f : α → List β)
    (k : Fin l.length) : olderSourceBlockStart l f k.val+(f (l.get k)).length≤(l.flatMap f).length := by
  induction l with
  | nil => exact Fin.elim0 k
  | cons a l ih =>
    refine Fin.cases ?_ ?_ k
    · simp [older_source_block_start_zero]
    · intro j
      have h := ih j
      simpa [older_source_block_start_cons,Nat.add_assoc,List.flatMap_cons] using Nat.add_le_add_left h (f a).length

theorem older_source_block_segment_get {α β : Type} (l : List α) (f : α → List β)
    (k : Fin l.length) (j : Fin (f (l.get k)).length) :
    (l.flatMap f)[olderSourceBlockStart l f k.val+j.val]?=some ((f (l.get k)).get j) := by
  induction l with
  | nil => exact Fin.elim0 k
  | cons a l ih =>
    revert j
    refine Fin.cases ?_ ?_ k
    · intro j
      change Fin (f a).length at j
      change (f a++l.flatMap f)[olderSourceBlockStart (a::l) f 0+j.val]?=some ((f a).get j)
      rw [older_source_block_start_zero,zero_add,List.getElem?_append_left j.2,List.getElem?_eq_getElem j.2]
      rfl
    · intro k j
      change (f a++l.flatMap f)[olderSourceBlockStart (a::l) f (k.val+1)+j.val]?=some ((f (l.get k)).get j)
      rw [older_source_block_start_cons,Nat.add_assoc,List.getElem?_append_right (by omega)]
      simpa only [Nat.add_sub_cancel_left] using ih k j

abbrev OlderSourceActiveColumn {n : Nat} (x : Assignment n) := {i : Fin n // x i=true}

def olderSourceActiveColumns {n : Nat} (x : Assignment n) : List (OlderSourceActiveColumn x) :=
  (List.finRange n).filterMap (fun i=>if h : x i=true then some ⟨i,h⟩ else none)

def olderSourceActiveBlock {n : Nat} (x : Assignment n) : List (OlderPackedActive n) :=
  (olderSourceActiveColumns x).map (fun i=>⟨(x,i.val),i.prop⟩)

theorem older_source_active_columns_complete {n : Nat} (x : Assignment n) (i : OlderSourceActiveColumn x) :
    i∈olderSourceActiveColumns x := by
  apply List.mem_filterMap.mpr
  exact ⟨i.val,by simp,by simp [i.prop]⟩

theorem older_source_active_columns_nodup {n : Nat} (x : Assignment n) :
    (olderSourceActiveColumns x).Nodup := by
  apply List.Nodup.filterMap ?_ (List.nodup_finRange n)
  intro a b i ha hb
  simp only [Option.mem_def] at ha hb
  split at ha
  · simp only [Option.some.injEq] at ha
    split at hb
    · exact (congrArg Subtype.val ha).trans (congrArg Subtype.val (Option.some.inj hb)).symm
    · simp at hb
  · simp at ha

theorem older_source_active_block_length {n : Nat} (x : Assignment n) :
    (olderSourceActiveBlock x).length=(olderSourceActiveColumns x).length := by simp [olderSourceActiveBlock]

theorem older_source_active_rows_flatten (n : Nat) :
    olderSourceActiveRows n=(olderSourceAssignments n).flatMap olderSourceActiveBlock := by
  unfold olderSourceActiveRows olderSourceActiveBlock olderSourceActiveColumns
  simp only [List.product,List.filterMap_flatMap,List.filterMap_map,List.map_filterMap]
  congr 1
  funext x
  apply List.filterMap_congr
  intro i hi
  by_cases h : x i=true <;> simp [h]

def olderSourceActiveStart {n : Nat} (x : Assignment n) : Nat :=
  olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock
    ((olderSourceAssignmentEquiv n).symm x).val

theorem older_source_active_segment_bound {n : Nat} (x : Assignment n) :
    olderSourceActiveStart x+(olderSourceActiveColumns x).length≤(olderSourceActiveRows n).length := by
  have h := older_source_block_segment_bound (olderSourceAssignments n) olderSourceActiveBlock
    ((olderSourceAssignmentEquiv n).symm x)
  simpa [olderSourceActiveStart,← older_source_active_rows_flatten,olderSourceAssignmentEquiv,
    olderSourceListEquiv,older_source_active_block_length] using h

theorem older_source_active_segment_get {n : Nat} (x : Assignment n)
    (j : Fin (olderSourceActiveColumns x).length) :
    (olderSourceActiveRows n)[olderSourceActiveStart x+j.val]?=
      some ⟨(x,((olderSourceActiveColumns x).get j).val),((olderSourceActiveColumns x).get j).prop⟩ := by
  let k := (olderSourceAssignmentEquiv n).symm x
  have hk : (olderSourceAssignments n).get k=x := (olderSourceAssignmentEquiv n).apply_symm_apply x
  have hh : ∀ j : Fin (olderSourceActiveColumns ((olderSourceAssignments n).get k)).length,
      (olderSourceActiveRows n)[olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock k.val+j.val]?=
      some ⟨(((olderSourceAssignments n).get k),((olderSourceActiveColumns ((olderSourceAssignments n).get k)).get j).val),
        ((olderSourceActiveColumns ((olderSourceAssignments n).get k)).get j).prop⟩ := by
    intro j
    have h := older_source_block_segment_get (olderSourceAssignments n) olderSourceActiveBlock k
      (j.cast (older_source_active_block_length _).symm)
    simpa [← older_source_active_rows_flatten,olderSourceActiveBlock,Fin.cast] using h
  rw [hk] at hh
  exact hh j

theorem older_source_active_columns_population {n : Nat} (x : Assignment n) :
    (olderSourceActiveColumns x).length=∑ i : Fin n,natBit (x i) := by
  rw [older_source_list_card _ (older_source_active_columns_nodup x) (older_source_active_columns_complete x)]
  change Fintype.card {i : Fin n // x i=true}=∑ i : Fin n,natBit (x i)
  rw [Fintype.card_subtype,Finset.card_eq_sum_ones,Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro i _
  simp [natBit]

def olderSourceActiveColumnEquiv {n : Nat} (x : Assignment n) :
    Fin (olderSourceActiveColumns x).length ≃ OlderSourceActiveColumn x :=
  olderSourceListEquiv _ (older_source_active_columns_nodup x) (older_source_active_columns_complete x)

theorem older_source_active_counter_step (n : Nat) (r : Fin (olderSourceAssignments n).length) :
    olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock (r.val+1)=
      olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock r.val+
      ∑ i : Fin n,natBit (olderSourceAssignmentEquiv n r i) := by
  rw [older_source_block_start_step,older_source_active_block_length,older_source_active_columns_population]
  rfl

theorem older_source_active_counter_final (n : Nat) :
    olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock (2^n)=(2^n/2)*n := by
  rw [← older_source_assignments_length,older_source_block_start_total,
    ← older_source_active_rows_flatten,older_source_active_rows_length]
  rw [older_source_assignments_length]

theorem older_source_active_column_global_rank {n : Nat} (x : Assignment n)
    (j : Fin (olderSourceActiveColumns x).length) :
    ((olderSourceActiveEquiv n).symm
      ⟨(x,((olderSourceActiveColumns x).get j).val),((olderSourceActiveColumns x).get j).prop⟩).val=
      olderSourceActiveStart x+j.val := by
  let k : Fin (olderSourceActiveRows n).length := ⟨olderSourceActiveStart x+j.val,by
    have h := older_source_active_segment_bound x
    omega⟩
  have hg := older_source_active_segment_get x j
  rw [List.getElem?_eq_getElem k.2] at hg
  have hk : olderSourceActiveEquiv n k=
      ⟨(x,((olderSourceActiveColumns x).get j).val),((olderSourceActiveColumns x).get j).prop⟩ :=
    Option.some.inj hg
  have h := congrArg (fun p=>((olderSourceActiveEquiv n).symm p).val) hk
  simpa only [Equiv.symm_apply_apply] using h.symm

theorem older_source_active_rank_interval {n : Nat} (x : Assignment n) (p : OlderPackedActive n) :
    (olderSourceActiveStart x≤((olderSourceActiveEquiv n).symm p).val ∧
      ((olderSourceActiveEquiv n).symm p).val<olderSourceActiveStart x+(olderSourceActiveColumns x).length) ↔
      p.1.1=x := by
  constructor
  · rintro ⟨hl,hu⟩
    let r := (olderSourceActiveEquiv n).symm p
    let j : Fin (olderSourceActiveColumns x).length := ⟨r.val-olderSourceActiveStart x,by omega⟩
    have hi : olderSourceActiveStart x+j.val=r.val := by dsimp [j,r];omega
    have h := older_source_active_segment_get x j
    rw [hi,List.getElem?_eq_getElem r.2] at h
    have hp : (olderSourceActiveRows n)[r.val]=p := (olderSourceActiveEquiv n).apply_symm_apply p
    rw [hp] at h
    exact congrArg (fun p : OlderPackedActive n=>p.1.1) (Option.some.inj h)
  · intro hx
    let i : OlderSourceActiveColumn x := ⟨p.1.2,by simpa only [← hx] using p.2⟩
    let j := (olderSourceActiveColumnEquiv x).symm i
    have he : (olderSourceActiveColumns x).get j=i := (olderSourceActiveColumnEquiv x).apply_symm_apply i
    have hr := older_source_active_column_global_rank x j
    have hp : (⟨(x,((olderSourceActiveColumns x).get j).val),((olderSourceActiveColumns x).get j).prop⟩ : OlderPackedActive n)=p := by
      apply Subtype.ext
      rw [he]
      exact Prod.ext hx.symm rfl
    rw [hp] at hr
    constructor <;> omega

theorem older_source_flat_address_bound {R W : Nat} (r : Fin R) (j : Fin W) :
    r.val*W+j.val<R*W := by
  have h := (finProdFinEquiv (r,j)).2
  simpa [finProdFinEquiv,Nat.add_comm,Nat.mul_comm] using h

theorem older_source_pair_division (r m : Nat) : r*m*(m-1)/2=r*m.choose 2 := by
  have h := congrArg (r*·) (older_packed_twice_pair_count m)
  have he : r*m*(m-1)=r*m.choose 2*2 := by
    simpa only [Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] using h.symm
  rw [he,Nat.mul_div_cancel _ (by decide : 0<2)]

theorem older_source_relative_coefficient_dimension (n m : Nat) :
    olderSynthesisSlotCount (n+m)-olderSynthesisSlotCount n=m*n+m+m.choose 2 := by
  have h := older_packed_coefficient_split_dimension n m
  simp only [olderSynthesisSlotCount] at h ⊢
  omega

theorem older_source_mixed_call_coefficient_bound {n m : Nat} (i : Fin n) (j : Fin m) :
    n*j.val+i.val<olderSynthesisSlotCount (n+m)-olderSynthesisSlotCount n := by
  have h := older_source_flat_address_bound j i
  rw [older_source_relative_coefficient_dimension]
  nlinarith

theorem older_source_linear_call_coefficient_bound (n : Nat) {m : Nat} (j : Fin m) :
    n*m+j.val<olderSynthesisSlotCount (n+m)-olderSynthesisSlotCount n := by
  rw [older_source_relative_coefficient_dimension]
  have h := j.2
  nlinarith

theorem older_source_pair_call_coefficient_bound (n : Nat) {m : Nat} (p : Fin (m.choose 2)) :
    (n+1)*m+p.val<olderSynthesisSlotCount (n+m)-olderSynthesisSlotCount n := by
  rw [older_source_relative_coefficient_dimension]
  have h := p.2
  nlinarith

theorem older_source_absolute_coefficient_bound {n m : Nat}
    (k : Fin (olderSynthesisSlotCount (n+m)-olderSynthesisSlotCount n)) :
    olderSynthesisSlotCount n+k.val<olderSynthesisSlotCount (n+m) := by
  have h := k.2
  omega

theorem older_source_table_call_bound {n m : Nat} (r : Fin (2^n)) (j : Fin m) :
    r.val*m+j.val<2^n*m := older_source_flat_address_bound r j

theorem older_source_pair_bit_call_bound {n m : Nat} (r : Fin (2^n)) (p : Fin (m.choose 2)) :
    r.val*m*(m-1)/2+p.val<2^n*m*(m-1)/2 := by
  rw [older_source_pair_division,older_source_pair_division]
  exact older_source_flat_address_bound r p

theorem older_source_pair_bit_s_selector_bound {n m : Nat} (r : Fin (2^n)) (p : Fin (m.choose 2)) :
    2^n*m+(r.val*m*(m-1)/2+p.val)<2^n*m+2^n*m*(m-1)/2 := by
  have h := older_source_pair_bit_call_bound r p
  omega

def olderSourceProductWidth (n m : Nat) : Nat :=
  olderPackedBundleCorrected n m+2^n*m.choose 2+2^n*m.choose 2*2

theorem older_source_product_width_split (n m : Nat) :
    olderSourceProductWidth n m=((2^n/2)*n)*m+2^n*m+3*(2^n*m.choose 2) := by
  unfold olderSourceProductWidth olderPackedBundleCorrected
  ring

theorem older_source_cross_call_product_bound {n m : Nat} (a : Fin ((2^n/2)*n)) (j : Fin m) :
    a.val*m+j.val<olderSourceProductWidth n m := by
  have h := older_source_flat_address_bound a j
  rw [older_source_product_width_split]
  omega

theorem older_source_linear_call_product_bound {n m : Nat} (r : Fin (2^n)) (j : Fin m) :
    (2^n/2)*m*n+r.val*m+j.val<olderSourceProductWidth n m := by
  have h := older_source_table_call_bound r j
  rw [older_source_product_width_split]
  have he : (2^n/2)*m*n=(2^n/2)*n*m := by ring
  rw [he]
  omega

theorem older_source_pair_call_product_bound {n m : Nat} (r : Fin (2^n)) (p : Fin (m.choose 2)) :
    olderPackedBundleCorrected n m+r.val*m*(m-1)/2+p.val<olderSourceProductWidth n m := by
  have h := older_source_pair_bit_call_bound r p
  rw [older_source_pair_division,older_source_pair_division] at h
  unfold olderSourceProductWidth
  rw [older_source_pair_division]
  omega

theorem older_source_extra_pair_call_product_bound {n m : Nat} (r : Fin (2^n))
    (p : Fin (m.choose 2)) (side : Fin 2) :
    olderPackedBundleCorrected n m+2^n*m*(m-1)/2+
      r.val*m*(m-1)/2*2+p.val*2+side.val<olderSourceProductWidth n m := by
  have h := older_source_flat_address_bound r p
  have hs := side.2
  unfold olderSourceProductWidth
  rw [older_source_pair_division,older_source_pair_division]
  omega

theorem older_source_fortet_z_selector_bound {n m : Nat} (r : Fin (2^n)) (p : Fin (m.choose 2)) :
    r.val*m*(m-1)/2+p.val<2^n*m*(m-1)/2+olderSourceProductWidth n m := by
  have h := older_source_pair_bit_call_bound r p
  omega

theorem older_source_table_mccormick_selector_bound {n m : Nat} (r : Fin (2^n)) (j : Fin m) :
    r.val*m+j.val<2^n*m+2^n*m*(m-1)/2 := by
  have h := older_source_table_call_bound r j
  omega

theorem older_source_active_interval_indicator {n : Nat} (x : Assignment n) (p : OlderPackedActive n) (w : Int) :
    (if olderSourceActiveStart x≤((olderSourceActiveEquiv n).symm p).val ∧
      ((olderSourceActiveEquiv n).symm p).val<olderSourceActiveStart x+∑ i : Fin n,natBit (x i)
      then w else 0)=(if p.1.1=x then w else 0) := by
  rw [← older_source_active_columns_population]
  simp only [older_source_active_rank_interval]

def olderSourceActiveSigmaEquiv (n : Nat) :
    OlderPackedActive n ≃ Σ x : Assignment n,OlderSourceActiveColumn x where
  toFun p:=⟨p.1.1,⟨p.1.2,p.2⟩⟩
  invFun p:=⟨(p.1,p.2.val),p.2.prop⟩
  left_inv _:=rfl
  right_inv _:=rfl

theorem older_source_active_sum_by_assignment (n : Nat) (f : OlderPackedActive n → Int) :
    (∑ p,f p)=∑ x : Assignment n,∑ i : OlderSourceActiveColumn x,f ⟨(x,i.val),i.prop⟩ := by
  classical
  have h := (olderSourceActiveSigmaEquiv n).symm.sum_comp f
  change (∑ p : Σ x : Assignment n,OlderSourceActiveColumn x,f ⟨(p.1,p.2.val),p.2.prop⟩)=∑ p,f p at h
  simpa only [Fintype.sum_sigma] using h.symm

end CryptoQUBO
