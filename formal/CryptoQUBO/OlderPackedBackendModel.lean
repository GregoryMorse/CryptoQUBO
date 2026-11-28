module
public import CryptoQUBO.OlderPackedBackendAcceptance
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

-- Exact mathematical interpretation of the pinned backend's integer variable
-- declarations and zero-filtered linear expressions. No optimizer assumption.
inductive OlderPackedVariableKind where | binary | integer
  deriving DecidableEq,BEq

def olderPackedBackendKind (b : Int × Int) : OlderPackedVariableKind :=
  if b=(0,1) then .binary else .integer

def olderPackedBackendVariables (n m : Nat) (C : Int) :
    List ((Int × Int) × OlderPackedVariableKind) :=
  (olderPackedLiteralDefaultBounds n m C).map (fun b=>(b,olderPackedBackendKind b))

def olderPackedRawIsBinary {n m : Nat} : OlderPackedRawSlot n m → Bool
  | .inr (.inl _) => true
  | .inr (.inr (.inl _)) => true
  | _ => false

def olderPackedBackendDomain (b : Int × Int) (kind : OlderPackedVariableKind) (z : Int) : Prop :=
  b.1≤z ∧ z≤b.2 ∧ (kind=.binary → z=0 ∨ z=1)

def olderPackedBackendSparseEntries (row : List Int) : List (Nat × Int) :=
  (olderSourceIndexedFrom 0 row).filter (fun p=>decide (p.2≠0))

def olderPackedBackendSparseDot (row values : List Int) : Int :=
  ((olderPackedBackendSparseEntries row).map (fun p=>p.2*(values[p.1]?).getD 0)).sum

def olderPackedBackendEq (rows : List OlderPackedEmittedConstraint) (values : List Int) : Prop :=
  ∀ rb∈rows,olderPackedBackendSparseDot rb.1 values=rb.2

def olderPackedBackendLe (rows : List OlderPackedEmittedConstraint) (values : List Int) : Prop :=
  ∀ rb∈rows,olderPackedBackendSparseDot rb.1 values≤rb.2

noncomputable def olderPackedBackendExactModel {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  (∀ i : Fin (olderPackedPhysicalWidths n m).sum,
    let b := ((olderPackedLiteralDefaultBounds n m C)[i.val]?).getD (0,0)
    olderPackedBackendDomain b (olderPackedBackendKind b) (v i)) ∧
  olderPackedBackendEq (olderPackedModeEq (m:=m) coeff known subs f) (List.ofFn v) ∧
  olderPackedBackendLe (olderPackedModeLe (m:=m) C coeff known strong f) (List.ofFn v)

theorem older_packed_backend_kind_binary (b : Int × Int) :
    olderPackedBackendKind b=.binary ↔ b=(0,1) := by
  unfold olderPackedBackendKind
  split <;> simp_all

theorem older_packed_backend_raw_binary {n m : Nat} (C : Int) (s : OlderPackedRawSlot n m) :
    (olderPackedRawLower C s,olderPackedRawUpper C s)=(0,1) ↔ olderPackedRawIsBinary s=true := by
  rcases s with c|t|p|c|t|p|e|z
  · rcases c with i|p|ji|j|p|u
    all_goals simp [olderPackedRawLower,olderPackedRawUpper,olderPackedCoefficientLower,
      olderPackedCoefficientUpper,olderPackedRawIsBinary,Prod.mk.injEq]
    all_goals omega
  · simp [olderPackedRawLower,olderPackedRawUpper,olderPackedRawIsBinary]
  · simp [olderPackedRawLower,olderPackedRawUpper,olderPackedRawIsBinary]
  all_goals simp [olderPackedRawLower,olderPackedRawUpper,olderPackedRawIsBinary,Prod.mk.injEq]
  all_goals omega

theorem older_packed_backend_slot_kind {n m : Nat} (C : Int) (s : OlderPackedRawSlot n m) :
    olderPackedBackendKind (olderPackedRawLower C s,olderPackedRawUpper C s)=
      if olderPackedRawIsBinary s then .binary else .integer := by
  simp only [olderPackedBackendKind,older_packed_backend_raw_binary]

theorem older_packed_backend_domain_exact (b : Int × Int) (z : Int) :
    olderPackedBackendDomain b (olderPackedBackendKind b) z ↔ b.1≤z ∧ z≤b.2 := by
  constructor
  · exact fun h=>⟨h.1,h.2.1⟩
  · rintro ⟨hl,hu⟩
    refine ⟨hl,hu,?_⟩
    intro hk
    have hb := (older_packed_backend_kind_binary b).mp hk
    rw [hb] at hl hu
    simp only at hl hu
    omega

theorem older_packed_backend_variables_length (n m : Nat) (C : Int) :
    (olderPackedBackendVariables n m C).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedBackendVariables,older_packed_literal_default_bounds_exact,older_packed_emitted_bounds_length]

theorem older_packed_backend_sparse_indices {row : List Int} {p : Nat × Int}
    (hp : p∈olderPackedBackendSparseEntries row) : p.1<row.length ∧ p.2≠0 := by
  obtain ⟨hm,hz⟩ := List.mem_filter.mp hp
  have h (k : Nat) (l : List Int) (p : Nat × Int) (hp : p∈olderSourceIndexedFrom k l) :
      k≤p.1 ∧ p.1<k+l.length := by
    induction l generalizing k with
    | nil => simp [olderSourceIndexedFrom] at hp
    | cons a l ih =>
      simp only [olderSourceIndexedFrom,List.mem_cons] at hp
      rcases hp with he|ht
      · subst p;simp
      · have hh := ih (k+1) ht;simp only [List.length_cons];omega
  have hi := h 0 row p hm
  exact ⟨by simpa using hi.2,of_decide_eq_true hz⟩

theorem older_packed_backend_zero_filter_sum (entries : List (Nat × Int)) (values : List Int) :
    ((entries.filter (fun p=>decide (p.2≠0))).map (fun p=>p.2*(values[p.1]?).getD 0)).sum=
      (entries.map (fun p=>p.2*(values[p.1]?).getD 0)).sum := by
  induction entries with
  | nil => rfl
  | cons a l ih =>
    by_cases ha : a.2=0
    · have hb : decide (a.2≠0)=false := by simp [ha]
      simp only [List.filter_cons]
      rw [hb]
      simpa only [Bool.false_eq_true,↓reduceIte,List.map_cons,List.sum_cons,ha,zero_mul,zero_add] using ih
    · have hb : decide (a.2≠0)=true := by simp [ha]
      simp only [List.filter_cons,hb,↓reduceIte,List.map_cons,List.sum_cons,ih]

theorem older_packed_backend_indexed_list (row : List Int) :
    olderSourceIndexedFrom 0 row=List.ofFn (fun i : Fin row.length=>(i.val,row.get i)) := by
  apply List.ext_get
  · simp [older_source_indexed_length]
  · intro i hi hj
    have h : i<row.length := by simpa only [older_source_indexed_length] using hi
    simpa only [List.get_eq_getElem,List.getElem_ofFn,Fin.cast_mk,Nat.zero_add] using older_source_indexed_get 0 row ⟨i,h⟩

theorem older_packed_backend_sparse_dot_ofFn {N : Nat} (row : List Int) (v : Fin N → Int)
    (h : row.length=N) : olderPackedBackendSparseDot row (List.ofFn v)=olderPackedListDot row (List.ofFn v) := by
  subst N
  rw [olderPackedBackendSparseDot,olderPackedBackendSparseEntries,older_packed_backend_zero_filter_sum,
    older_packed_backend_indexed_list,List.map_ofFn,List.sum_ofFn]
  have hv (i : Fin row.length) : ((List.ofFn v)[i.val]?).getD 0=v i := by
    have hi : i.val<(List.ofFn v).length := by simp
    rw [List.getElem?_eq_getElem hi,List.getElem_ofFn];rfl
  have hd := congrArg (fun l=>olderPackedListDot l (List.ofFn v)) (List.ofFn_get row)
  rw [older_packed_array_dot_list] at hd
  rw [← hd]
  simp only [Function.comp_def,hv,olderPackedArrayDot]


theorem older_packed_backend_eq_exact {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (hw : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum rows)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedBackendEq rows (List.ofFn v) ↔ olderPackedEmittedAllEq rows v := by
  unfold olderPackedBackendEq olderPackedEmittedAllEq
  constructor
  · intro h rb hr
    simpa only [older_packed_backend_sparse_dot_ofFn rb.1 v (hw rb hr)] using h rb hr
  · intro h rb hr
    simpa only [older_packed_backend_sparse_dot_ofFn rb.1 v (hw rb hr)] using h rb hr

theorem older_packed_backend_le_exact {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (hw : olderPackedEmittedHasWidth (olderPackedPhysicalWidths n m).sum rows)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedBackendLe rows (List.ofFn v) ↔ olderPackedEmittedAllLe rows v := by
  unfold olderPackedBackendLe olderPackedEmittedAllLe
  constructor
  · intro h rb hr
    simpa only [older_packed_backend_sparse_dot_ofFn rb.1 v (hw rb hr)] using h rb hr
  · intro h rb hr
    simpa only [older_packed_backend_sparse_dot_ofFn rb.1 v (hw rb hr)] using h rb hr

theorem older_packed_backend_model_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedBackendExactModel C coeff known strong subs f v ↔ olderPackedModeFeasible C coeff known strong subs f v := by
  have hb : (∀ i : Fin (olderPackedPhysicalWidths n m).sum,
    let b := ((olderPackedLiteralDefaultBounds n m C)[i.val]?).getD (0,0)
    olderPackedBackendDomain b (olderPackedBackendKind b) (v i)) ↔ olderPackedRawBounds C (olderPackedRawUnpack v) := by
    simp only [older_packed_backend_domain_exact,older_packed_candidate_bound_coordinate]
    unfold olderPackedRawBounds olderPackedRawUnpack
    constructor
    · intro h s;simpa only [Equiv.apply_symm_apply] using h ((olderPackedRawEquiv n m).symm s)
    · intro h i;simpa only [Equiv.symm_apply_apply] using h (olderPackedRawEquiv n m i)
  simp only [olderPackedBackendExactModel,olderPackedModeFeasible,hb,
    older_packed_backend_eq_exact _ (older_packed_mode_eq_width coeff known subs f),
    older_packed_backend_le_exact _ (older_packed_mode_le_width C coeff known strong f)]

theorem older_packed_backend_objective_exact {n m : Nat} (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedBackendSparseDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=
      olderPackedModeTableCost f (olderPackedRawTable (olderPackedRawUnpack v)) := by
  rw [older_packed_backend_sparse_dot_ofFn _ v (by simp [older_packed_literal_default_objective_exact,older_packed_emitted_objective_length]),
    older_packed_mode_objective_raw]

theorem older_packed_backend_candidate_validation {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true ↔
      values.length=(olderPackedPhysicalWidths n m).sum ∧
        olderPackedBackendExactModel C coeff known strong subs f (olderPackedCandidateVector (n:=n) (m:=m) values) := by
  rw [older_packed_candidate_check_exact,older_packed_backend_model_exact]

end CryptoQUBO
