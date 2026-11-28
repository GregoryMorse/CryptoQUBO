module
public import CryptoQUBO.OlderPackedEmittedProducts
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

-- Literal corrected default builder; acceptance requires the complete guarded batch.
-- Literal source control flow: scalar target, nonzero masks, active products,
-- each auxiliary linear product followed by its upper-pair products; finally
-- default basenum-selected table equalities, with auxiliary-major order.
abbrev OlderPackedEmittedConstraint := List Int × Int

noncomputable def olderPackedEmittedFortetBatch {n m : Nat} (x y z : OlderPackedRawSlot n m) :
    List OlderPackedEmittedConstraint :=
  (List.finRange 3).map (fun r=>(olderPackedEmittedFortet x y z r,(![0,0,1] : Fin 3 → Int) r))

noncomputable def olderPackedEmittedMcCormickBatch {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) :
    List OlderPackedEmittedConstraint :=
  (List.finRange 4).map (fun r=>(olderPackedEmittedMcCormick C c s z r,(![0,C,0,C] : Fin 4 → Int) r))

def olderPackedSourcePairsAt {m : Nat} (i : Fin m) : List (OlderJointPair m) :=
  (olderSourceUpperRow i).attach.map (fun j=>⟨(i,j.val),(older_source_upper_row_mem i j.val).mp j.prop⟩)

noncomputable def olderPackedEmittedPairBatch {n m : Nat} (C : Int) (x : Assignment n) (p : OlderJointPair m) :
    List OlderPackedEmittedConstraint :=
  olderPackedEmittedFortetBatch (olderPackedTableSlot x p.1.1) (olderPackedTableSlot x p.1.2) (olderPackedConjunctionSlot x p) ++
  olderPackedEmittedMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedConjunctionSlot x p) (olderPackedPairSlot x p) ++
  olderPackedEmittedMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.1) (olderPackedExtraSlot x p 0) ++
  olderPackedEmittedMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.2) (olderPackedExtraSlot x p 1)

noncomputable def olderPackedEmittedProductsAt {n m : Nat} (C : Int) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  (olderSourceActiveBlock x).flatMap (fun p=>(List.finRange m).flatMap (fun j=>
    olderPackedEmittedMcCormickBatch C (olderPackedMixedCoefficientSlot j p.1.2)
      (olderPackedTableSlot p.1.1 j) (olderPackedCrossSlot p j))) ++
  (List.finRange m).flatMap (fun i=>
    olderPackedEmittedMcCormickBatch C (olderPackedLinearCoefficientSlot i) (olderPackedTableSlot x i) (olderPackedLinearSlot x i) ++
    (olderPackedSourcePairsAt i).flatMap (olderPackedEmittedPairBatch C x))

noncomputable def olderPackedEmittedTableSelector {n m : Nat} (x : Assignment n) (j : Fin m) : List Int :=
  olderPackedNumericSelector (olderPackedPhysicalWidths n m).sum (olderPackedRawRank (olderPackedTableSlot x j))

def olderPackedEmittedBaseEq {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  if f x then [(olderPackedSemanticRow x (fun _ : Fin m=>false),0)] else []

def olderPackedEmittedBaseLe {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  if f x then [] else [((olderPackedSemanticRow x (fun _ : Fin m=>false)).map (fun a=> -a),-1)]

def olderPackedEmittedMaskLe {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  ((olderSourceAssignments m).filter (fun mask=>!((List.finRange m).all (fun j=>!(mask j))))).map
    (fun mask=>((olderPackedSemanticRow x mask).map (fun a=> -a),-olderSynthesisViolation f x))

noncomputable def olderPackedEmittedZeroChoiceEq {n m : Nat} (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (List.finRange m).flatMap (fun j=>(olderSourceAssignments n).flatMap (fun x=>
    if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n x))=0 then
      [(olderPackedEmittedTableSelector x j,0)] else []))

noncomputable def olderPackedEmittedDefaultEq {n m : Nat} (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (olderPackedEmittedBaseEq (m:=m) f) ++ olderPackedEmittedZeroChoiceEq (m:=m) f

noncomputable def olderPackedEmittedDefaultLe {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (fun x=>
    olderPackedEmittedBaseLe (m:=m) f x ++ olderPackedEmittedMaskLe (m:=m) f x ++ olderPackedEmittedProductsAt (m:=m) C x)

noncomputable def olderPackedEmittedDefaultBounds (n m : Nat) (C : Int) : List (Int × Int) :=
  (olderPackedRawSlots n m).map (fun s=>(olderPackedRawLower C s,olderPackedRawUpper C s))

noncomputable def olderPackedEmittedDefaultObjective {n m : Nat} (f : Assignment n → Bool) : List Int :=
  (olderPackedRawSlots n m).map (fun s=>match s with
    | .inr (.inl xj) => if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n xj.1))=0 then 1 else 0
    | _ => 0)

def olderPackedEmittedAllEq {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  ∀ rb∈rows,olderPackedListDot rb.1 (List.ofFn v)=rb.2

def olderPackedEmittedAllLe {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  ∀ rb∈rows,olderPackedListDot rb.1 (List.ofFn v)≤rb.2

noncomputable def olderPackedEmittedDefaultFeasible {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  (∀ (i : Fin (olderPackedEmittedDefaultBounds n m C).length),
    ((olderPackedEmittedDefaultBounds n m C).get i).1≤(List.ofFn v).get
      (i.cast (by simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length])) ∧
    (List.ofFn v).get (i.cast (by simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length]))≤
      ((olderPackedEmittedDefaultBounds n m C).get i).2) ∧
  olderPackedEmittedAllEq (olderPackedEmittedDefaultEq (m:=m) f) v ∧
  olderPackedEmittedAllLe (olderPackedEmittedDefaultLe (m:=m) C f) v

-- Next: prove all list lengths/full raw-coordinate bounds; base/mask selection;
-- full quantified product coverage in exactly this source order; default iff raw
-- program; bounded encoding iff; and objective zero on every feasible model.
-- Compile first, with statement/source inventory and prior-pin guards intact.

theorem older_packed_emitted_all_eq_append {n m : Nat} (a b : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (a++b) v ↔ olderPackedEmittedAllEq a v ∧ olderPackedEmittedAllEq b v := by
  simp [olderPackedEmittedAllEq,or_imp,forall_and]

theorem older_packed_emitted_all_le_append {n m : Nat} (a b : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (a++b) v ↔ olderPackedEmittedAllLe a v ∧ olderPackedEmittedAllLe b v := by
  simp [olderPackedEmittedAllLe,or_imp,forall_and]

theorem older_packed_emitted_all_eq_flatMap {α : Type} {n m : Nat} (l : List α)
    (f : α → List OlderPackedEmittedConstraint) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (l.flatMap f) v ↔ ∀ a∈l,olderPackedEmittedAllEq (f a) v := by
  constructor
  · intro h a ha rb hb
    exact h rb (List.mem_flatMap.mpr ⟨a,ha,hb⟩)
  · intro h rb hr
    obtain ⟨a,ha,hb⟩ := List.mem_flatMap.mp hr
    exact h a ha rb hb

theorem older_packed_emitted_all_le_flatMap {α : Type} {n m : Nat} (l : List α)
    (f : α → List OlderPackedEmittedConstraint) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (l.flatMap f) v ↔ ∀ a∈l,olderPackedEmittedAllLe (f a) v := by
  constructor
  · intro h a ha rb hb
    exact h rb (List.mem_flatMap.mpr ⟨a,ha,hb⟩)
  · intro h rb hr
    obtain ⟨a,ha,hb⟩ := List.mem_flatMap.mp hr
    exact h a ha rb hb

theorem older_packed_emitted_all_eq_map {α : Type} {n m : Nat} (l : List α)
    (f : α → OlderPackedEmittedConstraint) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (l.map f) v ↔ ∀ a∈l,olderPackedListDot (f a).1 (List.ofFn v)=(f a).2 := by
  simp [olderPackedEmittedAllEq]

theorem older_packed_emitted_all_le_map {α : Type} {n m : Nat} (l : List α)
    (f : α → OlderPackedEmittedConstraint) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (l.map f) v ↔ ∀ a∈l,olderPackedListDot (f a).1 (List.ofFn v)≤(f a).2 := by
  simp [olderPackedEmittedAllLe]

theorem older_packed_emitted_fortet_batch_exact {n m : Nat} (x y z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedEmittedFortetBatch x y z) v ↔
    ∀ r : Fin 3,olderPackedListDot (olderPackedEmittedFortet x y z r) (List.ofFn v)≤(![0,0,1] : Fin 3 → Int) r := by
  simp [olderPackedEmittedFortetBatch,older_packed_emitted_all_le_map]

theorem older_packed_emitted_mccormick_batch_exact {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedEmittedMcCormickBatch C c s z) v ↔
    ∀ r : Fin 4,olderPackedListDot (olderPackedEmittedMcCormick C c s z r) (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r := by
  simp [olderPackedEmittedMcCormickBatch,older_packed_emitted_all_le_map]

theorem older_packed_source_pairs_at_mem {m : Nat} (i : Fin m) (p : OlderJointPair m) :
    p∈olderPackedSourcePairsAt i ↔ p.1.1=i := by
  constructor
  · intro hp
    obtain ⟨j,_,hj⟩ := List.mem_map.mp hp
    exact (congrArg (fun q : OlderJointPair m=>q.1.1) hj).symm
  · intro hp
    apply List.mem_map.mpr
    refine ⟨⟨p.1.2,(older_source_upper_row_mem i p.1.2).mpr (by simpa [← hp] using p.2)⟩,by simp,?_⟩
    apply Subtype.ext
    exact Prod.ext hp.symm rfl

theorem older_packed_source_active_block_mem {n : Nat} (x : Assignment n) (p : OlderPackedActive n) :
    p∈olderSourceActiveBlock x ↔ p.1.1=x := by
  constructor
  · intro hp
    obtain ⟨i,_,hi⟩ := List.mem_map.mp hp
    exact (congrArg (fun q : OlderPackedActive n=>q.1.1) hi).symm
  · intro hp
    apply List.mem_map.mpr
    refine ⟨⟨p.1.2,by simpa [← hp] using p.2⟩,older_source_active_columns_complete x _,?_⟩
    apply Subtype.ext
    exact Prod.ext hp.symm rfl

theorem older_packed_list_dot_neg_left (a b : List Int) :
    olderPackedListDot (a.map (fun c=> -c)) b= -olderPackedListDot a b := by
  induction a generalizing b with
  | nil => cases b <;> rfl
  | cons a l ih =>
    cases b with
    | nil => rfl
    | cons b t =>
      have h := ih t
      unfold olderPackedListDot at h ⊢
      simpa only [List.map_cons,List.zipWith_cons_cons,List.sum_cons,neg_mul,neg_add] using congrArg (-a*b+·) h


theorem older_packed_emitted_products_collection {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    (∀ x : Assignment n,olderPackedEmittedAllLe (olderPackedEmittedProductsAt (m:=m) C x) v) ↔
      olderPackedEmittedProductRows C v := by
  simp only [olderPackedEmittedProductsAt,olderPackedEmittedPairBatch,
    older_packed_emitted_all_le_append,older_packed_emitted_all_le_flatMap,
    older_packed_emitted_fortet_batch_exact,older_packed_emitted_mccormick_batch_exact,
    older_packed_source_active_block_mem,older_packed_source_pairs_at_mem,List.mem_finRange,
    forall_true_left]
  unfold olderPackedEmittedProductRows
  constructor
  · intro h
    refine ⟨?_,?_,?_,?_,?_,?_⟩
    · intro x p r;exact (((h x).2 p.1.1).2 p rfl).1.1.1 r
    · intro p j r;exact (h p.1.1).1 p rfl j r
    · intro x j r;exact ((h x).2 j).1 r
    · intro x p r;exact (((h x).2 p.1.1).2 p rfl).1.1.2 r
    · intro x p r;exact (((h x).2 p.1.1).2 p rfl).1.2 r
    · intro x p r;exact (((h x).2 p.1.1).2 p rfl).2 r
  · rintro ⟨hf,hc,hl,hp,hs,ht⟩ x
    refine ⟨fun p _ j r=>hc p j r,fun i=>⟨fun r=>hl x i r,?_⟩⟩
    intro p _
    exact ⟨⟨⟨fun r=>hf x p r,fun r=>hp x p r⟩,fun r=>hs x p r⟩,fun r=>ht x p r⟩

theorem older_packed_emitted_table_selector_dot {n m : Nat} (x : Assignment n) (j : Fin m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedListDot (olderPackedEmittedTableSelector x j) (List.ofFn v)=olderPackedRawTable (olderPackedRawUnpack v) x j :=
  older_packed_numeric_selector_dot (olderPackedRawIndex (olderPackedTableSlot x j)) v

theorem older_packed_emitted_base_eq_exact {n m : Nat} (f : Assignment n → Bool) (x : Assignment n)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedEmittedBaseEq (m:=m) f x) v ↔
      (f x=true → olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false)) (List.ofFn v)=0) := by
  cases hf : f x <;> simp [olderPackedEmittedBaseEq,olderPackedEmittedAllEq,hf]

theorem older_packed_emitted_base_le_exact {n m : Nat} (f : Assignment n → Bool) (x : Assignment n)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedEmittedBaseLe (m:=m) f x) v ↔
      (f x=false → 1≤olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false)) (List.ofFn v)) := by
  cases hf : f x <;> simp [olderPackedEmittedBaseLe,olderPackedEmittedAllLe,hf,older_packed_list_dot_neg_left]

theorem older_packed_source_zero_mask_test {m : Nat} (mask : Assignment m) :
    (List.finRange m).all (fun j=>!(mask j))=true ↔ mask=(fun _=>false) := by
  simp only [List.all_eq_true,List.mem_finRange,forall_true_left,Bool.not_eq_true']
  exact ⟨fun h=>funext h,fun h=>by simp [h]⟩

theorem older_packed_emitted_mask_le_exact {n m : Nat} (f : Assignment n → Bool) (x : Assignment n)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedEmittedMaskLe (m:=m) f x) v ↔
      ∀ mask : Assignment m,mask≠(fun _=>false) → olderSynthesisViolation f x≤
        olderPackedListDot (olderPackedSemanticRow x mask) (List.ofFn v) := by
  simp only [olderPackedEmittedMaskLe,older_packed_emitted_all_le_map,List.mem_filter,
    older_source_assignments_complete,true_and,Bool.not_eq_true']
  have hm (mask : Assignment m) : (List.finRange m).all (fun j=>!(mask j))=false ↔ mask≠(fun _=>false) := by
    rw [Bool.eq_false_iff]
    exact not_congr (older_packed_source_zero_mask_test mask)
  simp only [hm,older_packed_list_dot_neg_left,neg_le_neg_iff]


theorem older_packed_emitted_zero_choice_exact {n m : Nat} (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedEmittedZeroChoiceEq (m:=m) f) v ↔
      olderPackedRawZeroChoice f (olderPackedRawUnpack v) := by
  simp only [olderPackedEmittedZeroChoiceEq,older_packed_emitted_all_eq_flatMap,
    List.mem_finRange,forall_true_left]
  have h (j : Fin m) (x : Assignment n) :
      olderPackedEmittedAllEq (if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n x))=0 then
        [(olderPackedEmittedTableSelector x j,0)] else []) v ↔
      (f x=false → olderPackedRawTable (olderPackedRawUnpack v) x j=0) := by
    simp only [older_source_basenum_unsatisfied_mask]
    by_cases hf : f x=false <;> simp [hf,olderPackedEmittedAllEq,older_packed_emitted_table_selector_dot]
  simp only [h,older_source_assignments_complete,forall_true_left]
  unfold olderPackedRawZeroChoice
  exact ⟨fun hz x j hf=>hz j x hf,fun hz j x hf=>hz x j hf⟩

theorem older_packed_emitted_default_eq_exact {n m : Nat} (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedEmittedDefaultEq (m:=m) f) v ↔
      (∀ x : Assignment n,f x=true → olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false)) (List.ofFn v)=0) ∧
      olderPackedRawZeroChoice f (olderPackedRawUnpack v) := by
  simp [olderPackedEmittedDefaultEq,older_packed_emitted_all_eq_append,
    older_packed_emitted_all_eq_flatMap,older_packed_emitted_base_eq_exact,
    older_source_assignments_complete,older_packed_emitted_zero_choice_exact]

theorem older_packed_emitted_default_le_exact {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedEmittedDefaultLe (m:=m) C f) v ↔
      (∀ x : Assignment n,f x=false → 1≤olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false)) (List.ofFn v)) ∧
      (∀ (x : Assignment n) (mask : Assignment m),mask≠(fun _=>false) → olderSynthesisViolation f x≤
        olderPackedListDot (olderPackedSemanticRow x mask) (List.ofFn v)) ∧
      olderPackedRawProductRows C (olderPackedRawUnpack v) := by
  rw [← older_packed_emitted_product_rows_exact C v,← older_packed_emitted_products_collection C v]
  simp only [olderPackedEmittedDefaultLe,older_packed_emitted_all_le_flatMap,
    older_source_assignments_complete,forall_true_left,older_packed_emitted_all_le_append,
    older_packed_emitted_base_le_exact,older_packed_emitted_mask_le_exact,forall_and]
  tauto


theorem older_packed_emitted_value_list {n m : Nat} (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    List.ofFn v=(olderPackedRawSlots n m).map (olderPackedRawUnpack v) := by
  have h := older_packed_raw_pack_list (olderPackedRawUnpack v)
  rwa [older_packed_raw_pack_unpack] at h

theorem older_packed_emitted_bounds_array (n m : Nat) (C : Int) :
    olderPackedEmittedDefaultBounds n m C=List.ofFn (fun i : Fin (olderPackedPhysicalWidths n m).sum=>
      (olderPackedRawLower C (olderPackedRawEquiv n m i),olderPackedRawUpper C (olderPackedRawEquiv n m i))) := by
  classical
  apply List.ext_get
  · simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length]
  · intro i hi hj
    simp [olderPackedEmittedDefaultBounds,olderPackedRawEquiv,olderSourceListEquiv]
    constructor <;> rfl

theorem older_packed_emitted_bounds_length (n m : Nat) (C : Int) :
    (olderPackedEmittedDefaultBounds n m C).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length]

theorem older_packed_emitted_bounds_exact {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    (∀ i : Fin (olderPackedEmittedDefaultBounds n m C).length,
      ((olderPackedEmittedDefaultBounds n m C).get i).1≤(List.ofFn v).get
        (i.cast (by simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length])) ∧
      (List.ofFn v).get (i.cast (by simp [olderPackedEmittedDefaultBounds,older_packed_raw_slots_length]))≤
        ((olderPackedEmittedDefaultBounds n m C).get i).2) ↔
      olderPackedRawBounds C (olderPackedRawUnpack v) := by
  classical
  let hl := older_packed_emitted_bounds_length n m C
  have hg (i : Fin (olderPackedEmittedDefaultBounds n m C).length) :
      (olderPackedEmittedDefaultBounds n m C).get i=
        (olderPackedRawLower C (olderPackedRawEquiv n m (i.cast hl)),
         olderPackedRawUpper C (olderPackedRawEquiv n m (i.cast hl))) := by
    let rows := List.ofFn (fun k : Fin (olderPackedPhysicalWidths n m).sum=>
      (olderPackedRawLower C (olderPackedRawEquiv n m k),olderPackedRawUpper C (olderPackedRawEquiv n m k)))
    have hj : i.val<rows.length := by simpa only [rows,List.length_ofFn,← hl] using i.isLt
    have he := congrArg (fun l : List (Int × Int)=>l[i.val]?) (older_packed_emitted_bounds_array n m C)
    rw [List.getElem?_eq_getElem i.isLt,List.getElem?_eq_getElem hj] at he
    have h := Option.some.inj he
    calc
      (olderPackedEmittedDefaultBounds n m C).get i = (olderPackedEmittedDefaultBounds n m C)[i.val] := List.get_eq_getElem
      _ = rows[i.val] := h
      _ = _ := by
        simp [rows,List.getElem_ofFn]
        constructor <;> rfl

  simp only [hg,List.get_ofFn]
  unfold olderPackedRawBounds olderPackedRawUnpack
  constructor
  · intro h s
    simpa only [Fin.cast_cast,Fin.cast_eq_self,Equiv.apply_symm_apply] using h (((olderPackedRawEquiv n m).symm s).cast hl.symm)
  · intro h i
    simpa only [Equiv.symm_apply_apply,Fin.cast_cast] using h (olderPackedRawEquiv n m (i.cast hl))

theorem older_packed_emitted_default_program_exact {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedDefaultFeasible C f v ↔ olderPackedRawIntegerProgram C f v := by
  simp only [olderPackedEmittedDefaultFeasible,older_packed_emitted_bounds_exact,
    older_packed_emitted_default_eq_exact,older_packed_emitted_default_le_exact,
    olderPackedRawIntegerProgram,olderPackedRawSemanticRows,← older_packed_emitted_value_list v]
  tauto

theorem older_packed_emitted_default_encoding {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,olderPackedEmittedDefaultFeasible C f v) ↔
      ∃ q : Quadratic (n+m),OlderSynthesisCoefficientBox C q ∧
        Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) := by
  simp only [older_packed_emitted_default_program_exact]
  exact older_packed_raw_integer_program_encoding C f

theorem older_packed_emitted_source_default_encoding (n m : Nat) (f : Assignment n → Bool) :
    (∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,
      olderPackedEmittedDefaultFeasible (2*(olderSynthesisSlotCount n : Int)) f v) ↔
      ∃ q : Quadratic (n+m),OlderSynthesisCoefficientBox (2*(olderSynthesisSlotCount n : Int)) q ∧
        Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) :=
  older_packed_emitted_default_encoding _ f


theorem older_packed_emitted_objective_length {n m : Nat} (f : Assignment n → Bool) :
    (olderPackedEmittedDefaultObjective (m:=m) f).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedEmittedDefaultObjective,older_packed_raw_slots_length]

theorem older_packed_emitted_zero_choice_objective {n m : Nat} (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hz : olderPackedRawZeroChoice f (olderPackedRawUnpack v)) :
    olderPackedListDot (olderPackedEmittedDefaultObjective (m:=m) f) (List.ofFn v)=0 := by
  rw [olderPackedEmittedDefaultObjective,older_packed_emitted_value_list v,older_packed_list_dot_maps]
  have h (s : OlderPackedRawSlot n m) :
      (match s with
        | .inr (.inl xj) => if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n xj.1))=0 then 1 else 0
        | _ => 0)*olderPackedRawUnpack v s=0 := by
    rcases s with c|t|p|c|t|p|e|z
    all_goals try simp only [zero_mul]
    by_cases hf : f t.1=false
    · have hm := (older_source_basenum_unsatisfied_mask f t.1).mpr hf
      simpa only [hm,↓reduceIte,one_mul,olderPackedRawTable] using hz t.1 t.2 hf
    · have hm : (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n t.1))≠0 :=
        fun hm=>hf ((older_source_basenum_unsatisfied_mask f t.1).mp hm)
      simp [hm]
  apply List.sum_eq_zero
  intro z hz
  obtain ⟨s,_,hs⟩ := List.mem_map.mp hz
  rw [← hs]
  exact h s

theorem older_packed_emitted_feasible_objective_zero {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hv : olderPackedEmittedDefaultFeasible C f v) :
    olderPackedListDot (olderPackedEmittedDefaultObjective (m:=m) f) (List.ofFn v)=0 :=
  older_packed_emitted_zero_choice_objective f v ((older_packed_emitted_default_program_exact C f v).mp hv).2.2.2


def olderPackedEmittedHasWidth (N : Nat) (rows : List OlderPackedEmittedConstraint) : Prop :=
  ∀ rb∈rows,rb.1.length=N

theorem older_packed_emitted_width_append (N : Nat) (a b : List OlderPackedEmittedConstraint) :
    olderPackedEmittedHasWidth N (a++b) ↔ olderPackedEmittedHasWidth N a ∧ olderPackedEmittedHasWidth N b := by
  simp [olderPackedEmittedHasWidth,or_imp,forall_and]

theorem older_packed_emitted_width_flatMap {α : Type} (N : Nat) (l : List α) (f : α → List OlderPackedEmittedConstraint) :
    olderPackedEmittedHasWidth N (l.flatMap f) ↔ ∀ a∈l,olderPackedEmittedHasWidth N (f a) := by
  constructor
  · intro h a ha rb hb
    exact h rb (List.mem_flatMap.mpr ⟨a,ha,hb⟩)
  · intro h rb hr
    obtain ⟨a,ha,hb⟩ := List.mem_flatMap.mp hr
    exact h a ha rb hb

theorem older_packed_emitted_width_map {α : Type} (N : Nat) (l : List α) (f : α → OlderPackedEmittedConstraint) :
    olderPackedEmittedHasWidth N (l.map f) ↔ ∀ a∈l,(f a).1.length=N := by
  simp [olderPackedEmittedHasWidth]

theorem older_packed_emitted_fortet_batch_width {n m : Nat} (x y z : OlderPackedRawSlot n m) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedFortetBatch x y z) := by
  simp [olderPackedEmittedFortetBatch,older_packed_emitted_width_map,older_packed_emitted_fortet_length]

theorem older_packed_emitted_mccormick_batch_width {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedMcCormickBatch C c s z) := by
  simp [olderPackedEmittedMcCormickBatch,older_packed_emitted_width_map,older_packed_emitted_mccormick_length]

theorem older_packed_emitted_product_factory_width {n m : Nat} (C : Int) (x : Assignment n) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedProductsAt (m:=m) C x) := by
  simp [olderPackedEmittedProductsAt,olderPackedEmittedPairBatch,
    older_packed_emitted_width_append,older_packed_emitted_width_flatMap,
    older_packed_emitted_fortet_batch_width,older_packed_emitted_mccormick_batch_width]

theorem older_packed_emitted_table_selector_width {n m : Nat} (x : Assignment n) (j : Fin m) :
    (olderPackedEmittedTableSelector x j).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedEmittedTableSelector,olderPackedNumericSelector]

theorem older_packed_emitted_base_eq_width {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedBaseEq (m:=m) f x) := by
  cases hf : f x <;> simp [olderPackedEmittedBaseEq,hf,olderPackedEmittedHasWidth,older_packed_semantic_row_length]

theorem older_packed_emitted_base_le_width {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedBaseLe (m:=m) f x) := by
  cases hf : f x <;> simp [olderPackedEmittedBaseLe,hf,olderPackedEmittedHasWidth,older_packed_semantic_row_length]

theorem older_packed_emitted_mask_le_width {n m : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedMaskLe (m:=m) f x) := by
  simp [olderPackedEmittedMaskLe,older_packed_emitted_width_map,older_packed_semantic_row_length]

theorem older_packed_emitted_zero_choice_width {n m : Nat} (f : Assignment n → Bool) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedZeroChoiceEq (m:=m) f) := by
  simp only [olderPackedEmittedZeroChoiceEq,older_packed_emitted_width_flatMap]
  intro j _ x _
  split_ifs <;> simp [olderPackedEmittedHasWidth,older_packed_emitted_table_selector_width]

theorem older_packed_emitted_default_eq_width {n m : Nat} (f : Assignment n → Bool) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedDefaultEq (m:=m) f) := by
  simp [olderPackedEmittedDefaultEq,older_packed_emitted_width_append,older_packed_emitted_width_flatMap,
    older_packed_emitted_base_eq_width,older_packed_emitted_zero_choice_width]

theorem older_packed_emitted_default_le_width {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedEmittedDefaultLe (m:=m) C f) := by
  simp [olderPackedEmittedDefaultLe,older_packed_emitted_width_append,older_packed_emitted_width_flatMap,
    older_packed_emitted_base_le_width,older_packed_emitted_mask_le_width,older_packed_emitted_product_factory_width]

end CryptoQUBO
