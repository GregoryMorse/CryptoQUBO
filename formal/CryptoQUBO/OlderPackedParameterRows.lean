module
public import CryptoQUBO.OlderPackedLiteralModel
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact integer coefficient / Boolean callback source domain. Index lists retain
-- negative and out-of-range values; known callbacks may outnumber table columns.
-- This is a parameter row contract, not an unconditional Encodes assertion.
def olderPackedMaskHits {m : Nat} (indices : List Int) (mask : Assignment m) : Bool :=
  (List.finRange m).any (fun j=>mask j && decide ((j.val : Int)∈indices))

def olderPackedAllowedMask {m : Nat} (known : List Int) (mask : Assignment m) : Bool :=
  !((List.finRange m).all (fun j=>!(mask j))) && !(olderPackedMaskHits known mask)

def olderPackedModeScale (coeff : Option Int) : Int := coeff.getD 1

def olderPackedModeBaseEq {n m : Nat} (coeff : Option Int) (f : Assignment n → Bool) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  if f x || coeff.isSome then [(olderPackedSemanticRow x (fun _ : Fin m=>false),olderSynthesisViolation f x)] else []

def olderPackedModeBaseLe {n m : Nat} (coeff : Option Int) (f : Assignment n → Bool) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  if f x || coeff.isSome then [] else
    [((olderPackedSemanticRow x (fun _ : Fin m=>false)).map (fun a=> -a),-olderSynthesisViolation f x)]

def olderPackedModeMaskEq {n m : Nat} (coeff : Option Int) (known : List Int)
    (f : Assignment n → Bool) (x : Assignment n) : List OlderPackedEmittedConstraint :=
  if coeff=some 1 then
    ((olderSourceAssignments m).filter (olderPackedAllowedMask known)).map
      (fun s=>(olderPackedSemanticRow x s,olderSynthesisViolation f x)) else []

def olderPackedModeMaskLe {n m : Nat} (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) (x : Assignment n) : List OlderPackedEmittedConstraint :=
  if coeff=some 1 then [] else
    ((olderSourceAssignments m).filter (olderPackedAllowedMask known)).map
      (fun s=>((olderPackedSemanticRow x s).map (fun a=> -a*olderPackedModeScale coeff),
        -(olderSynthesisViolation f x + bit (olderPackedMaskHits strong s))*olderPackedModeScale coeff))

def olderPackedModeTableSelector {n m : Nat} (x : Assignment n) (j : Nat) : List Int :=
  if h : j<m then olderPackedLiteralTableSelector x ⟨j,h⟩ else
    List.replicate (olderPackedPhysicalWidths n m).sum 0

def olderPackedModeKnownEq {n m : Nat} (f : Assignment n → Bool)
    (knownsubs : Option (List (Assignment n → Bool))) : List OlderPackedEmittedConstraint :=
  match knownsubs with
  | none => olderPackedLiteralZeroChoiceEq (m:=m) f
  | some subs => (olderSourceAssignments n).flatMap (fun x=>(List.finRange subs.length).map
      (fun j=>(olderPackedModeTableSelector (m:=m) x j.val,bit (subs.get j x))))

def olderPackedModeEq {n m : Nat} (coeff : Option Int) (known : List Int)
    (knownsubs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (fun x=>olderPackedModeBaseEq (m:=m) coeff f x ++
    olderPackedModeMaskEq (m:=m) coeff known f x) ++ olderPackedModeKnownEq (m:=m) f knownsubs

def olderPackedModeLe {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) : List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (fun x=>olderPackedModeBaseLe (m:=m) coeff f x ++
    olderPackedModeMaskLe (m:=m) coeff known strong f x ++ olderPackedLiteralProductsAt (m:=m) C x)

def olderPackedModeEnergy {n m : Nat} (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (x : Assignment n) (s : Assignment m) : Int :=
  olderPackedListDot (olderPackedSemanticRow x s) (List.ofFn v)

noncomputable def olderPackedModeTableValue {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (x : Assignment n) (j : Nat) : Int :=
  if h : j<m then olderPackedRawTable (olderPackedRawUnpack v) x ⟨j,h⟩ else 0

noncomputable def olderPackedModeKnownContract {n m : Nat} (f : Assignment n → Bool)
    (subs : Option (List (Assignment n → Bool))) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  match subs with
  | none => olderPackedRawZeroChoice f (olderPackedRawUnpack v)
  | some ls => ∀ x (j : Fin ls.length),olderPackedModeTableValue v x j.val=bit (ls.get j x)

noncomputable def olderPackedModeContract {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  olderPackedRawBounds C (olderPackedRawUnpack v) ∧
  olderPackedRawProductRows C (olderPackedRawUnpack v) ∧
  (∀ x,if coeff.isSome || f x then olderPackedModeEnergy v x (fun _=>false)=olderSynthesisViolation f x
    else olderSynthesisViolation f x≤olderPackedModeEnergy v x (fun _=>false)) ∧
  (∀ x s,olderPackedAllowedMask known s=true →
    if coeff=some 1 then olderPackedModeEnergy v x s=olderSynthesisViolation f x else
      olderPackedModeScale coeff*(olderSynthesisViolation f x + bit (olderPackedMaskHits strong s))≤
        olderPackedModeScale coeff*olderPackedModeEnergy v x s) ∧
  olderPackedModeKnownContract f subs v

noncomputable def olderPackedModeFeasible {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  olderPackedRawBounds C (olderPackedRawUnpack v) ∧
  olderPackedEmittedAllEq (olderPackedModeEq (m:=m) coeff known subs f) v ∧
  olderPackedEmittedAllLe (olderPackedModeLe (m:=m) C coeff known strong f) v

theorem older_packed_mask_hits_exact {m : Nat} (indices : List Int) (s : Assignment m) :
    olderPackedMaskHits indices s=true ↔ ∃ j : Fin m,s j=true ∧ (j.val : Int)∈indices := by
  simp [olderPackedMaskHits,List.any_eq_true]

theorem older_packed_allowed_mask_exact {m : Nat} (indices : List Int) (s : Assignment m) :
    olderPackedAllowedMask indices s=true ↔ s≠(fun _=>false) ∧
      ∀ j : Fin m,s j=true → (j.val : Int)∉indices := by
  have hz : (List.finRange m).all (fun j=>!(s j))=false ↔ s≠(fun _=>false) := by
    rw [Bool.eq_false_iff]
    exact not_congr (older_packed_source_zero_mask_test s)
  have hh : olderPackedMaskHits indices s=false ↔ ∀ j : Fin m,s j=true → (j.val : Int)∉indices := by
    constructor
    · intro hf j hj hi
      have ht := (older_packed_mask_hits_exact indices s).mpr ⟨j,hj,hi⟩
      rw [hf] at ht
      contradiction
    · intro h
      apply Bool.eq_false_iff.mpr
      intro ht
      obtain ⟨j,hj,hi⟩ := (older_packed_mask_hits_exact indices s).mp ht
      exact h j hj hi
  simp only [olderPackedAllowedMask,Bool.and_eq_true,Bool.not_eq_true',hz,hh]

theorem older_packed_mask_hits_invalid_indices {m : Nat} (indices : List Int)
    (h : ∀ z∈indices,z<0 ∨ (m : Int)≤z) (s : Assignment m) :
    olderPackedMaskHits indices s=false := by
  apply Bool.eq_false_iff.mpr
  intro ht
  obtain ⟨j,_,hj⟩ := (older_packed_mask_hits_exact indices s).mp ht
  have hb := h (j.val : Int) hj
  have hn := j.isLt
  omega

theorem older_packed_mode_list_dot_scale (k : Int) (a b : List Int) :
    olderPackedListDot (a.map (fun c=>c*k)) b=k*olderPackedListDot a b := by
  induction a generalizing b with
  | nil => cases b <;> simp [olderPackedListDot]
  | cons a l ih =>
    cases b with
    | nil => simp [olderPackedListDot]
    | cons b t =>
      simp only [List.map_cons,olderPackedListDot,List.zipWith_cons_cons,List.sum_cons]
      change a*k*b + olderPackedListDot (l.map (fun c=>c*k)) t = k*(a*b+olderPackedListDot l t)
      rw [ih];ring

theorem older_packed_mode_scaled_neg_dot (k : Int) (a b : List Int) :
    olderPackedListDot (a.map (fun c=> -c*k)) b= -(k*olderPackedListDot a b) := by
  have hm : a.map (fun c=> -c*k)=(a.map (fun c=> -c)).map (fun c=>c*k) := by simp
  rw [hm,older_packed_mode_list_dot_scale,older_packed_list_dot_neg_left,mul_neg]

theorem older_packed_mode_base_eq_exact {n m : Nat} (coeff : Option Int) (f : Assignment n → Bool)
    (x : Assignment n) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedModeBaseEq (m:=m) coeff f x) v ↔
      ((coeff.isSome || f x)=true → olderPackedModeEnergy v x (fun _=>false)=olderSynthesisViolation f x) := by
  cases coeff <;> cases hf : f x <;> simp [olderPackedModeBaseEq,olderPackedEmittedAllEq,olderPackedModeEnergy,hf]

theorem older_packed_mode_base_le_exact {n m : Nat} (coeff : Option Int) (f : Assignment n → Bool)
    (x : Assignment n) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedModeBaseLe (m:=m) coeff f x) v ↔
      ((coeff.isSome || f x)=false → olderSynthesisViolation f x≤olderPackedModeEnergy v x (fun _=>false)) := by
  cases coeff <;> cases hf : f x <;> simp [olderPackedModeBaseLe,olderPackedEmittedAllLe,olderPackedModeEnergy,hf,
    older_packed_list_dot_neg_left]

theorem older_packed_mode_mask_eq_exact {n m : Nat} (coeff : Option Int) (known : List Int)
    (f : Assignment n → Bool) (x : Assignment n) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedModeMaskEq (m:=m) coeff known f x) v ↔
      ∀ s : Assignment m,olderPackedAllowedMask known s=true → coeff=some 1 →
        olderPackedModeEnergy v x s=olderSynthesisViolation f x := by
  by_cases hc : coeff=some 1 <;>
    simp [olderPackedModeMaskEq,hc,olderPackedModeEnergy,
      older_source_assignments_complete,olderPackedEmittedAllEq]

theorem older_packed_mode_mask_le_exact {n m : Nat} (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) (x : Assignment n) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedModeMaskLe (m:=m) coeff known strong f x) v ↔
      ∀ s : Assignment m,olderPackedAllowedMask known s=true → coeff≠some 1 →
        olderPackedModeScale coeff*(olderSynthesisViolation f x+bit (olderPackedMaskHits strong s))≤
          olderPackedModeScale coeff*olderPackedModeEnergy v x s := by
  by_cases hc : coeff=some 1
  · simp [olderPackedModeMaskLe,hc,olderPackedEmittedAllLe]
  · have hn (a : Int) : -a*olderPackedModeScale coeff= -(olderPackedModeScale coeff*a) := by ring
    simp only [olderPackedModeMaskLe,hc,↓reduceIte,older_packed_emitted_all_le_map,
      List.mem_filter,older_source_assignments_complete,true_and]
    simp only [older_packed_mode_scaled_neg_dot]
    simp only [hn,neg_le_neg_iff,olderPackedModeEnergy]
    simp only [ne_eq,hc,not_false_eq_true,forall_true_left]

theorem older_packed_mode_table_selector_width {n m : Nat} (x : Assignment n) (j : Nat) :
    (olderPackedModeTableSelector (m:=m) x j).length=(olderPackedPhysicalWidths n m).sum := by
  unfold olderPackedModeTableSelector
  split <;> simp [older_packed_literal_table_selector_exact,older_packed_emitted_table_selector_width]

theorem older_packed_mode_table_selector_dot {n m : Nat} (x : Assignment n) (j : Nat)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedListDot (olderPackedModeTableSelector (m:=m) x j) (List.ofFn v)=olderPackedModeTableValue v x j := by
  unfold olderPackedModeTableSelector olderPackedModeTableValue
  split
  · rw [older_packed_literal_table_selector_exact,older_packed_emitted_table_selector_dot]
  · have hz : List.replicate (olderPackedPhysicalWidths n m).sum (0 : Int)=List.ofFn (fun _ : Fin (olderPackedPhysicalWidths n m).sum=> (0 : Int)) := by simp
    rw [hz]
    have hzero (a b : List Int) : olderPackedListDot (a.map (fun _=>0)) b=0 := by
      induction a generalizing b with
      | nil => cases b <;> rfl
      | cons a l ih =>
        cases b with
        | nil => rfl
        | cons b t =>
          change 0*b+olderPackedListDot (l.map (fun _=>0)) t=0
          rw [zero_mul,zero_add,ih]
    have hz' : List.ofFn (fun _ : Fin (olderPackedPhysicalWidths n m).sum=> (0 : Int))=
        (List.ofFn v).map (fun _=>0) := by rw [List.map_ofFn];rfl
    rw [hz']
    exact hzero (List.ofFn v) (List.ofFn v)

theorem older_packed_mode_known_exact {n m : Nat} (f : Assignment n → Bool)
    (subs : Option (List (Assignment n → Bool))) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedModeKnownEq (m:=m) f subs) v ↔ olderPackedModeKnownContract f subs v := by
  cases subs with
  | none =>
    simp only [olderPackedModeKnownEq,olderPackedModeKnownContract,older_packed_literal_zero_choice_exact]
    exact older_packed_emitted_zero_choice_exact f v
  | some ls =>
    simp [olderPackedModeKnownEq,olderPackedModeKnownContract,older_packed_emitted_all_eq_flatMap,
      older_packed_emitted_all_eq_map,older_source_assignments_complete,older_packed_mode_table_selector_dot]

theorem older_packed_mode_extra_known_forced_false {n m : Nat} (f : Assignment n → Bool)
    (subs : List (Assignment n → Bool)) (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hv : olderPackedEmittedAllEq (olderPackedModeKnownEq (m:=m) f (some subs)) v)
    (j : Fin subs.length) (hj : m≤j.val) (x : Assignment n) : subs.get j x=false := by
  have h := (older_packed_mode_known_exact f (some subs) v).mp hv x j
  simp [olderPackedModeTableValue,Nat.not_lt.mpr hj] at h
  cases hs : subs.get j x <;> simp_all [bit]

theorem older_packed_mode_positive_scale (k E V : Int) (hk : 0<k) :
    k*V≤k*E ↔ V≤E := by constructor <;> intro h <;> nlinarith

theorem older_packed_mode_zero_scale (E V : Int) : (0 : Int)*V≤0*E := by simp

theorem older_packed_mode_negative_scale (k E V : Int) (hk : k<0) :
    k*V≤k*E ↔ E≤V := mul_le_mul_left_of_neg hk


theorem older_packed_mode_eq_exact {n m : Nat} (coeff : Option Int) (known : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllEq (olderPackedModeEq (m:=m) coeff known subs f) v ↔
      (∀ x,(coeff.isSome || f x)=true → olderPackedModeEnergy v x (fun _=>false)=olderSynthesisViolation f x) ∧
      (∀ x s,olderPackedAllowedMask known s=true → coeff=some 1 →
        olderPackedModeEnergy v x s=olderSynthesisViolation f x) ∧ olderPackedModeKnownContract f subs v := by
  simp only [olderPackedModeEq,older_packed_emitted_all_eq_append,older_packed_emitted_all_eq_flatMap,
    older_source_assignments_complete,forall_true_left,older_packed_mode_base_eq_exact,
    older_packed_mode_mask_eq_exact,older_packed_mode_known_exact,forall_and]
  tauto

theorem older_packed_mode_le_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedModeLe (m:=m) C coeff known strong f) v ↔
      (∀ x,(coeff.isSome || f x)=false → olderSynthesisViolation f x≤olderPackedModeEnergy v x (fun _=>false)) ∧
      (∀ x s,olderPackedAllowedMask known s=true → coeff≠some 1 →
        olderPackedModeScale coeff*(olderSynthesisViolation f x+bit (olderPackedMaskHits strong s))≤
          olderPackedModeScale coeff*olderPackedModeEnergy v x s) ∧
      olderPackedRawProductRows C (olderPackedRawUnpack v) := by
  simp only [olderPackedModeLe,older_packed_emitted_all_le_flatMap,
    older_source_assignments_complete,forall_true_left,older_packed_emitted_all_le_append,
    older_packed_mode_base_le_exact,older_packed_mode_mask_le_exact,
    older_packed_literal_products_at_exact,forall_and]
  rw [older_packed_emitted_products_collection,older_packed_emitted_product_rows_exact]
  tauto

theorem older_packed_mode_program_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedModeFeasible C coeff known strong subs f v ↔ olderPackedModeContract C coeff known strong subs f v := by
  rw [olderPackedModeFeasible,older_packed_mode_eq_exact,older_packed_mode_le_exact]
  unfold olderPackedModeContract
  have hb : (∀ x,(coeff.isSome || f x)=true → olderPackedModeEnergy v x (fun _=>false)=olderSynthesisViolation f x) ∧
      (∀ x,(coeff.isSome || f x)=false → olderSynthesisViolation f x≤olderPackedModeEnergy v x (fun _=>false)) ↔
      ∀ x,if coeff.isSome || f x then olderPackedModeEnergy v x (fun _=>false)=olderSynthesisViolation f x
        else olderSynthesisViolation f x≤olderPackedModeEnergy v x (fun _=>false) := by
    constructor
    · rintro ⟨he,hl⟩ x
      cases hh : coeff.isSome || f x <;> simp only [Bool.false_eq_true,↓reduceIte]
      · exact hl x hh
      · exact he x hh
    · intro h
      constructor
      · intro x hx;simpa only [hx,↓reduceIte] using h x
      · intro x hx;simpa only [hx,Bool.false_eq_true,↓reduceIte] using h x
  have hm : (∀ x s,olderPackedAllowedMask known s=true → coeff=some 1 →
      olderPackedModeEnergy v x s=olderSynthesisViolation f x) ∧
      (∀ x s,olderPackedAllowedMask known s=true → coeff≠some 1 →
        olderPackedModeScale coeff*(olderSynthesisViolation f x+bit (olderPackedMaskHits strong s))≤
          olderPackedModeScale coeff*olderPackedModeEnergy v x s) ↔
      ∀ x s,olderPackedAllowedMask known s=true →
        if coeff=some 1 then olderPackedModeEnergy v x s=olderSynthesisViolation f x else
          olderPackedModeScale coeff*(olderSynthesisViolation f x+bit (olderPackedMaskHits strong s))≤
            olderPackedModeScale coeff*olderPackedModeEnergy v x s := by
    by_cases hc : coeff=some 1 <;> simp [hc]
  tauto

theorem older_packed_mode_eq_width {n m : Nat} (coeff : Option Int) (known : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedModeEq (m:=m) coeff known subs f) := by
  have hbase (x : Assignment n) : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum
      (olderPackedModeBaseEq (m:=m) coeff f x) := by
    unfold olderPackedModeBaseEq
    split <;> simp [olderPackedEmittedHasWidth,older_packed_semantic_row_length]
  have hmask (x : Assignment n) : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum
      (olderPackedModeMaskEq (m:=m) coeff known f x) := by
    unfold olderPackedModeMaskEq
    split
    · simp [older_packed_emitted_width_map,older_packed_semantic_row_length]
    · simp [olderPackedEmittedHasWidth]
  have hknown : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedModeKnownEq (m:=m) f subs) := by
    cases subs with
    | none =>
      rw [olderPackedModeKnownEq,older_packed_literal_zero_choice_exact]
      exact older_packed_emitted_zero_choice_width f
    | some ls => simp [olderPackedModeKnownEq,older_packed_emitted_width_flatMap,
        older_packed_emitted_width_map,older_packed_mode_table_selector_width]
  simp [olderPackedModeEq,older_packed_emitted_width_append,older_packed_emitted_width_flatMap,hbase,hmask,hknown]

theorem older_packed_mode_le_width {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (f : Assignment n → Bool) :
    olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum (olderPackedModeLe (m:=m) C coeff known strong f) := by
  have hbase (x : Assignment n) : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum
      (olderPackedModeBaseLe (m:=m) coeff f x) := by
    unfold olderPackedModeBaseLe
    split <;> simp [olderPackedEmittedHasWidth,older_packed_semantic_row_length]
  have hmask (x : Assignment n) : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum
      (olderPackedModeMaskLe (m:=m) coeff known strong f x) := by
    unfold olderPackedModeMaskLe
    split
    · simp [olderPackedEmittedHasWidth]
    · simp [older_packed_emitted_width_map,older_packed_semantic_row_length]
  simp [olderPackedModeLe,older_packed_emitted_width_append,older_packed_emitted_width_flatMap,hbase,hmask,
    older_packed_literal_products_at_exact,older_packed_emitted_product_factory_width]


theorem older_packed_mode_zero_mask_inequalities {n m : Nat} (known strong : List Int)
    (f : Assignment n → Bool) (x : Assignment n) (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedAllLe (olderPackedModeMaskLe (m:=m) (some 0) known strong f x) v := by
  rw [older_packed_mode_mask_le_exact]
  simp [olderPackedModeScale]

theorem older_packed_mode_one_ignores_strong {n m : Nat} (known a b : List Int)
    (f : Assignment n → Bool) (x : Assignment n) :
    olderPackedModeMaskLe (m:=m) (some 1) known a f x=olderPackedModeMaskLe (m:=m) (some 1) known b f x := by
  simp [olderPackedModeMaskLe]

theorem older_packed_mode_extra_true_infeasible {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : List (Assignment n → Bool)) (f : Assignment n → Bool)
    (j : Fin subs.length) (hj : m≤j.val) (x : Assignment n) (hx : subs.get j x=true) :
    ¬∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,
      olderPackedModeFeasible C coeff known strong (some subs) f v := by
  rintro ⟨v,hv⟩
  have hk := ((older_packed_mode_eq_exact coeff known (some subs) f v).mp hv.2.1).2.2
  have hf := older_packed_mode_extra_known_forced_false f subs v
    ((older_packed_mode_known_exact f (some subs) v).mpr hk) j hj x
  rw [hx] at hf
  contradiction

end CryptoQUBO
