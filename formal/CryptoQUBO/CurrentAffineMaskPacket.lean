module
public import CryptoQUBO.CurrentAffineGaussJordan
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Exact ordered range-filter serialization used by both source tuple comprehensions. -/
def currentAffineMaskSupport (width mask : Nat) : List (Fin width) :=
  (List.finRange width).filter (fun i => mask.testBit i)

def currentAffineMaskRows (width : Nat) (rows : Nat → Nat) : Fin width → List (Fin width) :=
  fun i => currentAffineMaskSupport width (rows i)

theorem current_affine_mask_support_mem (width mask : Nat) (i : Fin width) :
    i∈currentAffineMaskSupport width mask ↔ mask.testBit i=true := by
  simp [currentAffineMaskSupport,List.mem_finRange]

theorem current_affine_mask_support_count (width mask : Nat) (i : Fin width) :
    (currentAffineMaskSupport width mask).count i=if mask.testBit i then 1 else 0 := by
  cases hb : mask.testBit i with
  | false =>
    apply List.count_eq_zero_of_not_mem
    intro hi
    have h := (current_affine_mask_support_mem width mask i).mp hi
    rw [hb] at h
    contradiction
  | true =>
    exact (List.count_filter (p:=fun j : Fin width => mask.testBit j) (a:=i) (l:=List.finRange width) hb).trans (List.count_eq_one_of_mem (List.nodup_finRange width) (List.mem_finRange i))

theorem current_affine_mask_support_nodup (width mask : Nat) :
    (currentAffineMaskSupport width mask).Nodup := by
  exact (List.nodup_finRange width).filter _

theorem current_affine_mask_support_parity (width mask : Nat) (value : Nat → Bool) :
    xagSupportParity (currentAffineMaskSupport width mask) (fun i => value i)=
      currentAffineMaskParity width mask value := by
  induction width with
  | zero => rfl
  | succ width ih =>
    simp only [currentAffineMaskSupport,List.finRange_succ_last,List.filter_append,
      List.filter_map,xag_support_append,xag_support_reindex]
    change Bool.xor
      (xagSupportParity (currentAffineMaskSupport width mask) (fun i => value i))
      (xagSupportParity ([Fin.last width].filter (fun i => mask.testBit i)) (fun i => value i))=_
    rw [ih,currentAffineMaskParity]
    cases hb : mask.testBit width <;> simp [hb,xagSupportParity]

theorem current_affine_support_unit_count {width : Nat} (support : List (Fin width)) (j : Fin width) :
    xagSupportParity support (fun i => decide (i=j))=decide (support.count j%2=1) := by
  induction support with
  | nil => rfl
  | cons i rest ih =>
    rw [xagSupportParity,ih,List.count_cons]
    by_cases he : i=j
    · subst i
      simp only [decide_true,beq_self_eq_true,ite_true,Bool.true_xor]
      by_cases hm : rest.count j%2=1
      · have hn : (rest.count j+1)%2≠1 := by omega
        simp [hm,hn]
      · have hn : (rest.count j+1)%2=1 := by omega
        simp [hm,hn]
    · simp [he]

/-- Serialized semantic left inverses satisfy the EXACT accepted count guard. -/
theorem current_affine_mask_packet_count_check (width : Nat) (rows packet : Nat → Nat)
    (inverse : ∀ residual i,i<width → currentAffineMaskParity width (packet i)
      (fun j => currentAffineMaskParity width (rows j) residual)=residual i) :
    currentAffineBasisCountCheck (currentAffineMaskRows width packet) (currentAffineMaskRows width rows)=true := by
  apply decide_eq_true
  intro i j
  let value : Nat → Bool := fun k => decide (k=j.val)
  have h := inverse value i i.isLt
  have eqn : xagSupportParity
      (xagComposeSupportRows (currentAffineMaskRows width rows) (currentAffineMaskRows width packet i))
      (fun k => decide (k=j))=decide (i=j) := by
    rw [xag_support_row_composition_parity]
    change xagSupportParity (currentAffineMaskSupport width (packet i))
      (fun k => xagSupportParity (currentAffineMaskSupport width (rows k)) (fun l => decide (l=j)))=_
    have hv : (fun l : Fin width => decide (l=j))= (fun l : Fin width => value l) := by
      funext l
      simp only [value,Fin.ext_iff]
    rw [hv]
    simp_rw [current_affine_mask_support_parity]
    rw [current_affine_mask_support_parity width (packet i)
      (fun k => currentAffineMaskParity width (rows k) value)]
    simpa only [value,Fin.ext_iff] using h
  rw [current_affine_support_unit_count] at eqn
  by_cases he : i=j
  · subst j
    have hc : (xagComposeSupportRows (currentAffineMaskRows width rows)
        (currentAffineMaskRows width packet i)).count i%2=1 := of_decide_eq_true (by simpa only [decide_true] using eqn)
    simpa only [ite_true] using hc
  · have hc : (xagComposeSupportRows (currentAffineMaskRows width rows)
        (currentAffineMaskRows width packet i)).count j%2≠1 := by
      apply of_decide_eq_false
      simpa only [decide_eq_false he] using eqn
    simp only [ite_eq_right he]
    omega

/-- Original rank acceptance produces a packet passing the actual serialized count guard. -/
theorem current_affine_mask_producer_checked (width : Nat) (rows : Nat → Nat)
    (keys : Finset Nat) (values : Nat → Nat)
    (trace : CurrentAffineRankTrace (List.ofFn (fun i : Fin width => rows i)) keys values)
    (bound : ∀ i,i<width → rows i<2^width) (full : keys.card=width) :
    ∃ final packet,currentAffineGaussRun width width 0 rows (fun i => 2^i)=some (final,packet) ∧
      (∀ i,i<width → final i=2^i) ∧ (∀ i,i<width → packet i<2^width) ∧
      currentAffineBasisCountCheck (currentAffineMaskRows width packet) (currentAffineMaskRows width rows)=true := by
  obtain ⟨final,packet,run,hid,hb,hi⟩ := current_affine_gauss_producer_from_rank_guard width rows keys values trace bound full
  exact ⟨final,packet,run,hid,hb,current_affine_mask_packet_count_check width rows packet hi⟩

theorem current_affine_mask_and_unit (mask j : Nat) :
    mask &&& (1 <<< j)=if mask.testBit j then 2^j else 0 := by
  rw [Nat.shiftLeft_eq,Nat.one_mul]
  cases hb : mask.testBit j <;> apply Nat.eq_of_testBit_eq <;> intro k
  · by_cases he : j=k
    · subst k;simp [Nat.testBit_and,hb]
    · simp [Nat.testBit_and,he]
  · by_cases he : j=k
    · subst k;simp [Nat.testBit_and,hb]
    · simp [Nat.testBit_and,he]

/-- Exact Python range/filter predicate, including the integer AND/nonzero conversion. -/
theorem current_affine_mask_support_source_range (width mask : Nat) :
    (currentAffineMaskSupport width mask).map Fin.val=
      (List.range width).filter (fun j => decide (mask &&& (1 <<< j)≠0)) := by
  have hr : ∀ n,(List.finRange n).map Fin.val=List.range n := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih =>
      rw [List.finRange_succ_last,List.map_append,List.map_map]
      change (List.finRange n).map Fin.val++[n]=List.range (n+1)
      rw [ih,List.range_succ]
  unfold currentAffineMaskSupport
  change ((List.finRange width).filter ((fun j : Nat => mask.testBit j) ∘ Fin.val)).map Fin.val=_
  rw [← List.filter_map,hr]
  congr 1
  funext j
  rw [current_affine_mask_and_unit]
  cases mask.testBit j <;> simp

/-- Rank, full inverse production, exact count validation, and accepted projection compose. -/
theorem current_affine_mask_producer_projection (width : Nat) (masks : Nat → Nat)
    (keys : Finset Nat) (values : Nat → Nat)
    (rankTrace : CurrentAffineRankTrace (List.ofFn (fun i : Fin width => masks i)) keys values)
    (bound : ∀ i,i<width → masks i<2^width) (full : keys.card=width)
    (rows : Fin width → Finset String × Bool) :
    ∃ final packet,currentAffineGaussRun width width 0 masks (fun i => 2^i)=some (final,packet) ∧
      (∀ i,i<width → final i=2^i) ∧ (∀ i,i<width → packet i<2^width) ∧
      currentAffineBasisCountCheck (currentAffineMaskRows width packet) (currentAffineMaskRows width masks)=true ∧
      ∀ hidden after,(CurrentAffineProjectionTrace hidden
        (currentAffineBasisRows rows (currentAffineMaskRows width masks)) after) →
        ∀ value,currentAffineSystemTruth (currentAffineCleanup after []) value ↔
          ∃ original,(∀ name,name∉hidden → original name=value name) ∧
            currentAffineSystemTruth (List.ofFn rows) original := by
  obtain ⟨final,packet,run,identity,pb,check⟩ := current_affine_mask_producer_checked width masks keys values rankTrace bound full
  refine ⟨final,packet,run,identity,pb,check,?_⟩
  intro hidden after trace value
  exact current_affine_count_checked_projection_complete rows (currentAffineMaskRows width packet)
    (currentAffineMaskRows width masks) check hidden after trace value

end CryptoQUBO
