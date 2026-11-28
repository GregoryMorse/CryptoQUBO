module
public import CryptoQUBO.CurrentAffineMaskPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Source accumulator: output-name occurrences, XOR input mask, XOR constant. -/
def currentAffineSourceStep {n : Nat} (outputs : Fin n → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool)
    (state : List String × Nat × Bool) (i : Fin n) : List String × Nat × Bool :=
  (state.1++[outputs i],state.2.1 ^^^ masks i,Bool.xor state.2.2 (constants i))

def currentAffineSourceNames {m : Nat} (inputs : Fin m → String)
    (state : List String × Nat × Bool) : List String :=
  state.1++(currentAffineMaskSupport m state.2.1).map inputs

def currentAffineSourceStateRow {m : Nat} (inputs : Fin m → String)
    (state : List String × Nat × Bool) : Finset String × Bool :=
  (currentXorOddSupport (currentAffineSourceNames inputs state),state.2.2)

def currentAffineSourceRows {n m : Nat} (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool) : Fin n → Finset String × Bool :=
  fun i => currentAffineSourceStateRow inputs ([outputs i],masks i,constants i)

def currentAffineSourceExpandRow {n m : Nat} (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool) (support : List (Fin n)) : Finset String × Bool :=
  currentAffineSourceStateRow inputs
    (support.foldl (currentAffineSourceStep outputs masks constants) ([],0,false))

def currentAffineSourceExpandedRows {n m : Nat} (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool) (selected : Nat → Nat) : List (Finset String × Bool) :=
  List.ofFn (fun i : Fin n => currentAffineSourceExpandRow outputs inputs masks constants
    (currentAffineMaskSupport n (selected i)))

theorem current_affine_source_list_append (left right : List String) (value : String → Bool) :
    currentXorListParity (left++right) value=
      Bool.xor (currentXorListParity left value) (currentXorListParity right value) := by
  induction left with
  | nil => simp [currentXorListParity]
  | cons name names ih =>
    change Bool.xor (value name) (currentXorListParity (names++right) value)=_
    rw [ih]
    exact (Bool.xor_assoc _ _ _).symm

theorem current_affine_source_named_support {m : Nat} (support : List (Fin m))
    (inputs : Fin m → String) (value : String → Bool) :
    currentXorListParity (support.map inputs) value=xagSupportParity support (fun i => value (inputs i)) := by
  induction support with
  | nil => rfl
  | cons i rest ih =>
    change Bool.xor (value (inputs i)) (currentXorListParity (rest.map inputs) value)=_
    rw [ih]
    rfl

theorem current_affine_source_state_error {m : Nat} (inputs : Fin m → String)
    (state : List String × Nat × Bool) (value : String → Bool) :
    currentAffineRowError (currentAffineSourceStateRow inputs state) value=
      Bool.xor (Bool.xor (currentXorListParity state.1 value)
        (xagSupportParity (currentAffineMaskSupport m state.2.1) (fun i => value (inputs i)))) state.2.2 := by
  simp only [currentAffineRowError,currentAffineSourceStateRow,currentAffineSourceNames,
    current_xor_odd_support_parity,current_affine_source_list_append,current_affine_source_named_support]

theorem current_affine_source_mask_xor {m : Nat} (inputs : Fin m → String)
    (a b : Nat) (value : String → Bool) :
    xagSupportParity (currentAffineMaskSupport m (a ^^^ b)) (fun i => value (inputs i))=
      Bool.xor (xagSupportParity (currentAffineMaskSupport m a) (fun i => value (inputs i)))
        (xagSupportParity (currentAffineMaskSupport m b) (fun i => value (inputs i))) := by
  let extended : Nat → Bool := fun j => if h : j<m then value (inputs ⟨j,h⟩) else false
  have he : (fun i : Fin m => value (inputs i))=(fun i : Fin m => extended i) := by
    funext i
    simp only [extended,dite_eq_left i.isLt]
  rw [he,current_affine_mask_support_parity,current_affine_mask_support_parity,
    current_affine_mask_support_parity,current_affine_mask_parity_xor]

theorem current_affine_source_step_error {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (state : List String × Nat × Bool) (i : Fin n) (value : String → Bool) :
    currentAffineRowError (currentAffineSourceStateRow inputs
      (currentAffineSourceStep outputs masks constants state i)) value=
      Bool.xor (currentAffineRowError (currentAffineSourceStateRow inputs state) value)
        (currentAffineRowError (currentAffineSourceRows outputs inputs masks constants i) value) := by
  simp only [currentAffineSourceRows,current_affine_source_state_error,currentAffineSourceStep,
    current_affine_source_list_append,current_affine_source_mask_xor]
  have single : currentXorListParity [outputs i] value=value (outputs i) := by
    simp [currentXorListParity]
  rw [single]
  cases currentXorListParity state.1 value <;>
    cases xagSupportParity (currentAffineMaskSupport m state.2.1) (fun i => value (inputs i)) <;>
    cases state.2.2 <;> cases value (outputs i) <;>
    cases xagSupportParity (currentAffineMaskSupport m (masks i)) (fun i => value (inputs i)) <;>
    cases constants i <;> rfl

theorem current_affine_source_fold_error {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (support : List (Fin n)) (state : List String × Nat × Bool) (value : String → Bool) :
    currentAffineRowError (currentAffineSourceStateRow inputs
      (support.foldl (currentAffineSourceStep outputs masks constants) state)) value=
      Bool.xor (currentAffineRowError (currentAffineSourceStateRow inputs state) value)
        (xagSupportParity support (fun i => currentAffineRowError
          (currentAffineSourceRows outputs inputs masks constants i) value)) := by
  induction support generalizing state with
  | nil => simp only [List.foldl_nil,xagSupportParity,Bool.xor_false]
  | cons i rest ih =>
    rw [List.foldl_cons,ih,current_affine_source_step_error,xagSupportParity,Bool.xor_assoc]

theorem current_affine_source_expand_error {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (support : List (Fin n)) (value : String → Bool) :
    currentAffineRowError (currentAffineSourceExpandRow outputs inputs masks constants support) value=
      currentAffineRowError
        (currentAffineCombineRows (currentAffineSourceRows outputs inputs masks constants) support) value := by
  rw [currentAffineSourceExpandRow,current_affine_source_fold_error,current_affine_combine_rows_error]
  have hz : currentAffineRowError (currentAffineSourceStateRow inputs ([],0,false)) value=false := by
    rw [current_affine_source_state_error]
    have he : currentAffineMaskSupport m 0=[] := by simp [currentAffineMaskSupport]
    simp [he,currentXorListParity,xagSupportParity]
  rw [hz,Bool.false_xor]

theorem current_affine_source_fold_names {n : Nat} (outputs : Fin n → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool) (support : List (Fin n))
    (state : List String × Nat × Bool) :
    (support.foldl (currentAffineSourceStep outputs masks constants) state).1=state.1++support.map outputs := by
  induction support generalizing state with
  | nil => simp
  | cons i rest ih =>
    rw [List.foldl_cons,ih]
    simp only [currentAffineSourceStep,List.map_cons,List.append_assoc,List.singleton_append]

/-- Removing ONE chosen output occurrence exactly preserves the emitted equation. -/
theorem current_affine_source_erase_one_relation {m : Nat} (inputs : Fin m → String)
    (state : List String × Nat × Bool) (output : String)
    (present : output∈currentAffineSourceNames inputs state) (value : String → Bool) :
    (value output=Bool.xor state.2.2
      (currentXorListParity ((currentAffineSourceNames inputs state).erase output) value)) ↔
      currentAffineRowTruth (currentAffineSourceStateRow inputs state) value := by
  change _ ↔ currentXorSetParity (currentXorOddSupport (currentAffineSourceNames inputs state)) value=state.2.2
  rw [current_xor_odd_support_parity,← current_xor_erase_one_parity _ output present value]
  cases value output <;>
    cases currentXorListParity ((currentAffineSourceNames inputs state).erase output) value <;>
    cases state.2.2 <;> decide

theorem current_affine_source_selected_output_present {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (support : List (Fin n)) (i : Fin n) (member : i∈support) :
    outputs i∈currentAffineSourceNames inputs
      (support.foldl (currentAffineSourceStep outputs masks constants) ([],0,false)) := by
  unfold currentAffineSourceNames
  rw [current_affine_source_fold_names]
  simp only [List.nil_append]
  exact List.mem_append_left _ (List.mem_map.mpr ⟨i,member,rfl⟩)

theorem current_affine_source_system_basis {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (selected : Nat → Nat) (value : String → Bool) :
    currentAffineSystemTruth (currentAffineSourceExpandedRows outputs inputs masks constants selected) value ↔
      currentAffineSystemTruth (currentAffineBasisRows
        (currentAffineSourceRows outputs inputs masks constants) (currentAffineMaskRows n selected)) value := by
  simp only [currentAffineSystemTruth,currentAffineSourceExpandedRows,currentAffineBasisRows,
    List.mem_ofFn,forall_exists_index,forall_apply_eq_imp_iff,← current_affine_row_error_false]
  apply forall_congr'
  intro i
  rw [current_affine_source_expand_error]
  rfl

/-- Source-emitted rows, original rank, actual inverse serialization, and projection compose. -/
theorem current_affine_source_rank_projection {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (selected : Nat → Nat) (keys : Finset Nat) (values : Nat → Nat)
    (rankTrace : CurrentAffineRankTrace (List.ofFn (fun i : Fin n => selected i)) keys values)
    (bound : ∀ i,i<n → selected i<2^n) (full : keys.card=n) :
    ∃ final packet,currentAffineGaussRun n n 0 selected (fun i => 2^i)=some (final,packet) ∧
      (∀ i,i<n → final i=2^i) ∧ (∀ i,i<n → packet i<2^n) ∧
      currentAffineBasisCountCheck (currentAffineMaskRows n packet) (currentAffineMaskRows n selected)=true ∧
      ∀ hidden after,CurrentAffineProjectionTrace hidden
        (currentAffineSourceExpandedRows outputs inputs masks constants selected) after →
        ∀ value,currentAffineSystemTruth (currentAffineCleanup after []) value ↔
          ∃ original,(∀ name,name∉hidden → original name=value name) ∧
            currentAffineSystemTruth (List.ofFn (currentAffineSourceRows outputs inputs masks constants)) original := by
  obtain ⟨final,packet,run,identity,pb,check⟩ := current_affine_mask_producer_checked n selected keys values rankTrace bound full
  refine ⟨final,packet,run,identity,pb,check,?_⟩
  intro hidden after trace value
  rw [current_affine_projected_system_complete hidden _ after trace value]
  have hs : ∀ original,currentAffineSystemTruth
      (currentAffineSourceExpandedRows outputs inputs masks constants selected) original ↔
        currentAffineSystemTruth (List.ofFn (currentAffineSourceRows outputs inputs masks constants)) original := by
    intro original
    rw [current_affine_source_system_basis]
    exact current_affine_basis_transform_correct _ (currentAffineMaskRows n packet)
      (currentAffineMaskRows n selected) (current_affine_basis_count_check_sound _ _ check) original
  simp_rw [hs]

theorem current_affine_source_positive_mask_member (width mask : Nat)
    (positive : mask≠0) (bound : mask<2^width) :
    ∃ i : Fin width,i∈currentAffineMaskSupport width mask := by
  obtain ⟨j,hbit⟩ := Nat.exists_testBit_of_ne_zero positive
  have hj : j<width := by
    by_contra hn
    have hp : 2^width≤2^j := Nat.pow_le_pow_of_le (by decide) (by omega)
    have hm := Nat.ge_two_pow_of_testBit hbit
    omega
  exact ⟨⟨j,hj⟩,(current_affine_mask_support_mem width mask ⟨j,hj⟩).mpr hbit⟩

/-- Actual output/remaining-input opcode is the complete selected original equation. -/
theorem current_affine_source_emitted_relation {n m : Nat} (outputs : Fin n → String)
    (inputs : Fin m → String) (masks : Fin n → Nat) (constants : Fin n → Bool)
    (support : List (Fin n)) (i : Fin n) (member : i∈support) (value : String → Bool) :
    let state := support.foldl (currentAffineSourceStep outputs masks constants) ([],0,false)
    (value (outputs i)=Bool.xor state.2.2
      (currentXorListParity ((currentAffineSourceNames inputs state).erase (outputs i)) value)) ↔
      currentAffineRowTruth
        (currentAffineCombineRows (currentAffineSourceRows outputs inputs masks constants) support) value := by
  dsimp only
  rw [current_affine_source_erase_one_relation inputs _ (outputs i)
    (current_affine_source_selected_output_present outputs inputs masks constants support i member) value]
  simp only [← current_affine_row_error_false]
  change currentAffineRowError (currentAffineSourceExpandRow outputs inputs masks constants support) value=false ↔ _
  rw [current_affine_source_expand_error]

end CryptoQUBO
